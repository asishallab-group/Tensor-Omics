#include <src/macros.h>

!> AUTHOR_AARON_SCHROEDER
!| String-keyed hashmap (`character -> integer(int32)`) and hashset (`character` membership),
!| implemented as power-of-two-sized bucket arrays with separate chaining, hashed with XXH3 from
!| the system's xxhash library (libxxhash, linked through fpm.toml). Both containers double
!| their bucket array of their own accord when a key is added to one more than three quarters
!| full, so a caller never sizes one twice; a size given to create only saves the growths.
!|
!| A key is hashed and compared without its trailing blanks: `'a'` and `'a  '` are one key, and
!| so are `''` and `' '`. Leading blanks, case and every other character count.
!|
!| Create a container before use and destroy it after; one never created, or destroyed, holds no
!| key and takes none. Do not assign containers: an assignment copies only the pointer to the
!| table, so the copy shares it, and any create, put or destroy through one copy may leave the
!| other dangling (a create destroys first, a growing put frees the old table) or with a stale
!| count. Separate containers may be used in separate threads; a create, put or destroy must not
!| run alongside any other use of the same one.
module f42_xxh3_hashmap
    use f42_safeguard
    use, intrinsic :: iso_c_binding, only: c_loc, c_size_t
    use iso_fortran_env, only: int32, int64
    use f42_math_impl, only: next_power_of_two
    use f42_config, only: DEBUG, debug_hashing
    use tox_errors, only: set_ok, set_err, is_err, check_io_stat, ERR_INVALID_INPUT, ERR_POINTER_NULL
    M_IMPLICIT_NONE
    private

    public :: hashmap_type, hashmap_create, hashmap_destroy, hashmap_get, hashmap_put
    public :: hashset_type, hashset_create, hashset_destroy, hashset_put, is_in_hashset
    public :: HASHMAP_MAX_INITIAL_SIZE, HASHMAP_KEY_NOT_FOUND

    !> XXH3_64bits from the system's xxhash library (libxxhash), which hashes the string keys.
    interface
        function xxh3_hash_c(key, length) bind(C, name="XXH3_64bits")
            use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_int64_t
            M_IMPLICIT_NONE
            type(c_ptr), value :: key
                !! C pointer to the start of the key's character data.
            integer(c_size_t), value :: length
                !! Number of bytes to hash starting at `key` (`size_t` in xxhash.h).
            integer(c_int64_t) :: xxh3_hash_c
                !! The resulting 64-bit hash value.
        end function xxh3_hash_c
    end interface

    !> Singly-linked list node used for separate chaining in [[f42_xxh3_hashmap(module):hashmap_type(type)]].
    type :: hashmap_node_type
        character(len=:), allocatable :: key
            !! The stored key, without trailing blanks.
        integer(int32) :: value
            !! The value associated with `key`.
        type(hashmap_node_type), pointer :: next => null()
            !! Next node in this bucket's chain, or null if this is the last node.
    end type hashmap_node_type

    !> Singly-linked list node used for separate chaining in [[f42_xxh3_hashmap(module):hashset_type(type)]].
    type :: hashset_node_type
        character(len=:), allocatable :: key
            !! The stored key, without trailing blanks.
        type(hashset_node_type), pointer :: next => null()
            !! Next node in this bucket's chain, or null if this is the last node.
    end type hashset_node_type

    ! Parameters
    integer(int32), parameter :: MIN_BUCKETS = 128
        !! The fewest buckets a table has.
    integer(int32), parameter :: DEFAULT_BUCKETS = 1024
        !! The buckets of a table created without a size, enough for 768 keys.
    integer(int32), parameter :: MAX_BUCKETS = 2**30
        !! The most buckets a table has: the largest power of two of `integer(int32)`. A table
        !! this large grows no more, and its chains get longer instead.
    integer(int32), parameter :: HASHMAP_KEY_NOT_FOUND = -1_int32
        !! What [[f42_xxh3_hashmap(module):hashmap_get(function)]] returns for a key the map does
        !! not hold. A stored value of -1 comes back the same, so a map whose values may be -1
        !! cannot tell it from a missing key: store indices, or other values that cannot be -1.
    integer(int32), parameter :: HASHMAP_MAX_INITIAL_SIZE = 3*(MAX_BUCKETS/4)
        !! The largest `initial_size` that hashmap_create and hashset_create take: 805306368 keys,
        !! whose 4/3 is exactly the largest table, 2**30 buckets (tens of GiB before any key; the
        !! bytes per bucket depend on the compiler).

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Base type for hashmap and hashset (currently)
    type :: hashmap_base
        integer(int32) :: size = 0
            !! Number of buckets: a power of two from 128 to 2**30, or 0 without a table.
        integer(int32) :: count = 0
            !! Number of keys currently stored.
    end type hashmap_base

    !> Hashmap of `character` keys to `integer(int32)` values, using separate chaining over a
    !| power-of-two-sized bucket array. Use it through hashmap_create, hashmap_put, hashmap_get
    !| and hashmap_destroy; the components are public for reading only.
    type, extends(hashmap_base) :: hashmap_type
        type(hashmap_node_type), pointer :: buckets(:) => null()
            !! Bucket array; `buckets(i)%next` heads the chain for bucket `i` (the bucket
            !! elements themselves only ever use their `next` pointer, never `key`/`value`).
    end type hashmap_type

    !> Hashset of `character` keys, using separate chaining over a power-of-two-sized bucket array.
    !| Use it through hashset_create, hashset_put, is_in_hashset and hashset_destroy; the
    !| components are public for reading only.
    type, extends(hashmap_base) :: hashset_type
        type(hashset_node_type), pointer :: buckets(:) => null()
            !! Bucket array; `buckets(i)%next` heads the chain for bucket `i` (the bucket
            !! elements themselves only ever use their `next` pointer, never `key`/`value`).
    end type hashset_type

contains

    !> AUTHOR_AARON_SCHROEDER
    !| Create the hashmap. A map created before is destroyed first, so creating one again empties it.
    !| An `initial_size` below 0 or above HASHMAP_MAX_INITIAL_SIZE is refused with
    !| ERR_INVALID_INPUT naming argument 2, and a table that cannot be allocated with
    !| ERR_ALLOC_FAIL; either way the map is left without a table, as after a destroy.
    subroutine hashmap_create(map, initial_size, ierr)
        type(hashmap_type), intent(inout) :: map
            !! Hashmap object to create
        integer(int32), intent(in), optional :: initial_size
            !! How many keys the table should take without growing: it gets the smallest power of
            !! two of at least 4/3 of that many buckets, and at least 128; default: 1024 buckets
        integer(int32), intent(out) :: ierr
            !! Error code

        integer(int32) :: alloc_stat

        call set_ok(ierr)
        call hashmap_destroy(map)
        call hashmap_base_create(map, initial_size, ierr)
        if (is_err(ierr)) return

        allocate (map%buckets(map%size), stat=alloc_stat)
        call check_io_stat(alloc_stat, ierr)
        if (is_err(ierr)) then
            map%size = 0
            return
        end if

        if (DEBUG) print *, "Hashmap created with size:", map%size
    end subroutine hashmap_create

    !> AUTHOR_AARON_SCHROEDER
    !| Create the hashset. A set created before is destroyed first, so creating one again empties it.
    !| An `initial_size` below 0 or above HASHMAP_MAX_INITIAL_SIZE is refused with
    !| ERR_INVALID_INPUT naming argument 2, and a table that cannot be allocated with
    !| ERR_ALLOC_FAIL; either way the set is left without a table, as after a destroy.
    subroutine hashset_create(set, initial_size, ierr)
        type(hashset_type), intent(inout) :: set
            !! Hashset object to create
        integer(int32), intent(in), optional :: initial_size
            !! How many keys the table should take without growing: it gets the smallest power of
            !! two of at least 4/3 of that many buckets, and at least 128; default: 1024 buckets
        integer(int32), intent(out) :: ierr
            !! Error code

        integer(int32) :: alloc_stat

        call set_ok(ierr)
        call hashset_destroy(set)
        call hashmap_base_create(set, initial_size, ierr)
        if (is_err(ierr)) return

        allocate (set%buckets(set%size), stat=alloc_stat)
        call check_io_stat(alloc_stat, ierr)
        if (is_err(ierr)) then
            set%size = 0
            return
        end if

        if (DEBUG) print *, "Hashset created with size:", set%size
    end subroutine hashset_create

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Helper for creating hashmap-likes: the bucket count, or ERR_INVALID_INPUT for an
    !| `initial_size` below 0 or above HASHMAP_MAX_INITIAL_SIZE, with a size of 0 then.
    subroutine hashmap_base_create(map, initial_size, ierr)
        class(hashmap_base), intent(inout) :: map
            !! Hashmap object to create
        integer(int32), intent(in), optional :: initial_size
            !! How many keys the table should take without growing: it gets the smallest power of
            !! two of at least 4/3 of that many buckets, and at least 128; default: 1024 buckets
        integer(int32), intent(inout) :: ierr
            !! Error code; argument 2 names `initial_size`, as in both create procedures

        map%count = 0
        if (.not. present(initial_size)) then
            map%size = DEFAULT_BUCKETS
        else if (initial_size < 0 .or. initial_size > HASHMAP_MAX_INITIAL_SIZE) then
            map%size = 0
            call set_err(ierr, ERR_INVALID_INPUT, 2_int32)
        else
            map%size = bucket_count_for(initial_size)
        end if
    end subroutine hashmap_base_create

    !> The bucket count for `n_keys` expected keys: the smallest power of two of at least 4n/3
    !| buckets, so that n keys fill at most three quarters of them, and at least MIN_BUCKETS.
    !| Computed in integers: a power of two is at least 4n/3 exactly when it is at least the
    !| ceiling of 4n/3.
    function bucket_count_for(n_keys) result(n_buckets)
        integer(int32), intent(in) :: n_keys
            !! The keys the table should take without growing
        integer(int32) :: n_buckets
            !! A power of two from MIN_BUCKETS to MAX_BUCKETS

        integer(int64) :: buckets_needed

        buckets_needed = (4_int64*n_keys + 2_int64)/3_int64 ! ceiling(4n/3) for n >= 0
        n_buckets = max(MIN_BUCKETS, next_power_of_two(int(min(buckets_needed, int(MAX_BUCKETS, int64)), int32)))
    end function bucket_count_for

    !> Whether a table of `n_buckets` holding `n_keys` is more than three quarters full, so that the
    !| next key added grows it.
    pure logical function is_over_load(n_keys, n_buckets)
        integer(int32), intent(in) :: n_keys
            !! The keys the table holds
        integer(int32), intent(in) :: n_buckets
            !! Its bucket count

        is_over_load = 4_int64*n_keys > 3_int64*n_buckets
    end function is_over_load

    !> AUTHOR_AARON_SCHROEDER
    !| Destroy the hashmap: free its table and every key, leaving size and count 0. A map never
    !| created, or destroyed already, is left as it is.
    subroutine hashmap_destroy(map)
        type(hashmap_type), intent(inout) :: map
            !! The hashmap to delete

        integer(int32) :: i
        type(hashmap_node_type), pointer :: current, next

        if (associated(map%buckets)) then
            do i = 1, map%size
                current => map%buckets(i)%next
                do while (associated(current))
                    next => current%next
                    deallocate (current)
                    current => next
                end do
            end do
            deallocate (map%buckets)
            nullify (map%buckets)
        end if

        map%size = 0
        map%count = 0
    end subroutine hashmap_destroy

    !> AUTHOR_AARON_SCHROEDER
    !| Destroy the set: free its table and every key, leaving size and count 0. A set never
    !| created, or destroyed already, is left as it is.
    subroutine hashset_destroy(set)
        type(hashset_type), intent(inout) :: set
            !! The set to delete

        integer(int32) :: i
        type(hashset_node_type), pointer :: current, next

        if (associated(set%buckets)) then
            do i = 1, set%size
                current => set%buckets(i)%next
                do while (associated(current))
                    next => current%next
                    deallocate (current)
                    current => next
                end do
            end do
            deallocate (set%buckets)
            nullify (set%buckets)
        end if

        set%size = 0
        set%count = 0
    end subroutine hashset_destroy

    !> AUTHOR_AARON_SCHROEDER
    !| The bucket of `key` in a table of `table_size` buckets, from the XXH3 hash of the key without
    !| its trailing blanks, which is read where it lies: no copy is made.
    function xxh3_hash_fortran(key, table_size) result(hash_idx)
        character(len=*), intent(in), target :: key
            !! key to hash; its trailing blanks are not hashed
        integer(int32), intent(in) :: table_size
            !! table size
        integer(int32) :: hash_idx
            !! resulting hash

        integer(int64) :: hash_val
        integer :: key_len

        key_len = len_trim(key)

        ! An empty/all-blank key has no character to point at; taking c_loc of a zero-length
        ! target is not well-defined, so special-case it with a fixed hash instead of calling into C.
        if (key_len == 0) then
            hash_val = 0_int64
        else
            hash_val = xxh3_hash_c(c_loc(key), int(key_len, c_size_t))
        end if
        ! table_size is always a power of two (see bucket_count_for and the resize procedures),
        ! so `hash mod table_size` can be computed as a bitmask AND against (table_size - 1) instead of
        ! the more expensive integer modulo/division.
        hash_idx = int(iand(hash_val, int(table_size - 1, int64)) + 1, int32)
    end function xxh3_hash_fortran

    !> AUTHOR_AARON_SCHROEDER
    !| Insert a key-value pair, or give a key the map holds its new value; only a new key can grow
    !| the table. A map without a table (never created, or destroyed) is refused
    !| with ERR_POINTER_NULL naming argument 1; a node, or the larger table a growth needs, that
    !| cannot be allocated gives ERR_ALLOC_FAIL, and either leaves the map as it was.
    subroutine hashmap_put(map, key, value, ierr)
        type(hashmap_type), intent(inout) :: map
            !! hashmap to insert into
        character(len=*), intent(in) :: key
            !! Key to store
        integer(int32), intent(in) :: value
            !! value to store
        integer(int32), intent(out) :: ierr
            !! Error code

        integer(int32) :: hash_idx, alloc_stat
        type(hashmap_node_type), pointer :: new_node, current

        call set_ok(ierr)

        ! a map never created, or destroyed, has no table to put into
        if (.not. associated(map%buckets)) then
            call set_err(ierr, ERR_POINTER_NULL, 1_int32)
            return
        end if

        if (debug_hashing) print *, "PUT: ", trim(key), " -> ", value

        ! Compute hash index
        hash_idx = xxh3_hash_fortran(key, map%size)

        if (debug_hashing) print *, "  Hash index:", hash_idx

        ! Check if key already exists
        current => map%buckets(hash_idx)%next
        do while (associated(current))
            if (current%key == key) then
                ! Key exists - update value
                current%value = value
                if (DEBUG) print *, "Warning: Duplicate key updated value: ", trim(key)
                return
            end if
            current => current%next
        end do

        ! Key doesn't exist: its node first, then a table more than three quarters full grows, so
        ! that any allocation that fails leaves the map as it was
        allocate (new_node, stat=alloc_stat)
        call check_io_stat(alloc_stat, ierr)
        if (is_err(ierr)) return
        allocate (character(len=len_trim(key)) :: new_node%key, stat=alloc_stat)
        call check_io_stat(alloc_stat, ierr)
        if (is_err(ierr)) then
            deallocate (new_node)
            return
        end if
        new_node%key(:) = key ! the stored key has no trailing blanks
        new_node%value = value
        if (is_over_load(map%count, map%size)) then
            call resize_hashmap(map, ierr)
            if (is_err(ierr)) then
                deallocate (new_node)
                return
            end if
            hash_idx = xxh3_hash_fortran(key, map%size)
        end if
        new_node%next => map%buckets(hash_idx)%next
        map%buckets(hash_idx)%next => new_node
        map%count = map%count + 1

        if (debug_hashing) print *, "  Added new key, count:", map%count
    end subroutine hashmap_put

    !> AUTHOR_AARON_SCHROEDER
    !| Insert a key. A key the set holds already is refused with ERR_INVALID_INPUT, not argument
    !| related, and never grows the table. A set without a table (never created, or destroyed) is
    !| refused with ERR_POINTER_NULL naming argument 1; a node, or the larger table a growth needs,
    !| that cannot be allocated gives ERR_ALLOC_FAIL. Any refusal leaves the set as it was.
    subroutine hashset_put(set, key, ierr)
        type(hashset_type), intent(inout) :: set
            !! hashset to insert into
        character(len=*), intent(in) :: key
            !! Key to store
        integer(int32), intent(out) :: ierr
            !! Error code

        integer(int32) :: hash_idx, alloc_stat
        type(hashset_node_type), pointer :: new_node, current
        call set_ok(ierr)

        ! a set never created, or destroyed, has no table to put into
        if (.not. associated(set%buckets)) then
            call set_err(ierr, ERR_POINTER_NULL, 1_int32)
            return
        end if

        if (debug_hashing) print *, "PUT: ", trim(key)

        ! Compute hash index
        hash_idx = xxh3_hash_fortran(key, set%size)

        if (debug_hashing) print *, "  Hash index:", hash_idx

        ! Check if key already exists
        current => set%buckets(hash_idx)%next
        do while (associated(current))
            if (current%key == key) then
                call set_err(ierr, ERR_INVALID_INPUT)
                if (DEBUG) print *, "Warning: Duplicate key"
                return
            end if
            current => current%next
        end do

        ! Key doesn't exist: its node first, then a table more than three quarters full grows, so
        ! that any allocation that fails leaves the set as it was
        allocate (new_node, stat=alloc_stat)
        call check_io_stat(alloc_stat, ierr)
        if (is_err(ierr)) return
        allocate (character(len=len_trim(key)) :: new_node%key, stat=alloc_stat)
        call check_io_stat(alloc_stat, ierr)
        if (is_err(ierr)) then
            deallocate (new_node)
            return
        end if
        new_node%key(:) = key ! the stored key has no trailing blanks
        if (is_over_load(set%count, set%size)) then
            call resize_hashset(set, ierr)
            if (is_err(ierr)) then
                deallocate (new_node)
                return
            end if
            hash_idx = xxh3_hash_fortran(key, set%size)
        end if
        new_node%next => set%buckets(hash_idx)%next
        set%buckets(hash_idx)%next => new_node
        set%count = set%count + 1

        if (debug_hashing) print *, "  Added new key, count:", set%count
    end subroutine hashset_put

    !> AUTHOR_AARON_SCHROEDER
    !| Checks whether `key` is a member of `hashset`; a set without a table (never created, or
    !| destroyed) has no member.
    logical function is_in_hashset(hashset, key) result(res)
        type(hashset_type), intent(in) :: hashset
            !! Hashset to query
        character(len=*), intent(in) :: key
            !! Key to look for
        type(hashset_node_type), pointer :: current
        integer(int32) :: hash_idx

        res = .false.
        ! a set never created, or destroyed, holds no key
        if (.not. associated(hashset%buckets)) return

        hash_idx = xxh3_hash_fortran(key, hashset%size)
        current => hashset%buckets(hash_idx)%next
        do while (associated(current))
            if (current%key == key) then
                res = .true.
                if (debug_hashing) print *, "FOUND"
                return
            end if
            current => current%next
        end do
    end function

    !> AUTHOR_AARON_SCHROEDER
    !| Lookup a key: its value, or HASHMAP_KEY_NOT_FOUND for a key the map does not hold, and for
    !| any key in a map without a table (never created, or destroyed). A stored -1 looks the same.
    function hashmap_get(map, key) result(value)
        type(hashmap_type), intent(in) :: map
            !! hashmap
        character(len=*), intent(in) :: key
            !! key to look for
        integer(int32) :: value
            !! the value stored with `key`, or HASHMAP_KEY_NOT_FOUND

        integer(int32) :: hash_idx
        type(hashmap_node_type), pointer :: current

        value = HASHMAP_KEY_NOT_FOUND
        ! a map never created, or destroyed, holds no key
        if (.not. associated(map%buckets)) return

        if (debug_hashing) print *, "GET: ", trim(key)

        ! Compute hash index
        hash_idx = xxh3_hash_fortran(key, map%size)

        if (debug_hashing) print *, "  Hash index:", hash_idx

        ! Search for the key in the bucket
        current => map%buckets(hash_idx)%next
        do while (associated(current))
            if (current%key == key) then
                value = current%value
                if (debug_hashing) print *, "  FOUND: ", value
                return
            end if
            current => current%next
        end do

        if (DEBUG) print *, "  NOT FOUND"
    end function hashmap_get

    !> AUTHOR_AARON_SCHROEDER
    !| Doubles the buckets of a map, up to MAX_BUCKETS, by moving every node to its bucket in the
    !| new table: no key is copied, and no node allocated or freed. If the new bucket array cannot
    !| be allocated, the map is left as it was, with ERR_ALLOC_FAIL.
    subroutine resize_hashmap(map, ierr)
        type(hashmap_type), intent(inout) :: map
            !! map to resize
        integer(int32), intent(inout) :: ierr
            !! Error code

        type(hashmap_node_type), pointer :: new_buckets(:), node, next_node
        integer(int32) :: i_bucket, new_size, new_idx, alloc_stat

        if (map%size >= MAX_BUCKETS) return
        new_size = 2*map%size
        if (DEBUG) print *, "Resizing hashmap from ", map%size, " to ", new_size

        allocate (new_buckets(new_size), stat=alloc_stat)
        call check_io_stat(alloc_stat, ierr)
        if (is_err(ierr)) return
        do i_bucket = 1, map%size
            node => map%buckets(i_bucket)%next
            do while (associated(node))
                next_node => node%next
                new_idx = xxh3_hash_fortran(node%key, new_size)
                node%next => new_buckets(new_idx)%next
                new_buckets(new_idx)%next => node
                node => next_node
            end do
        end do

        deallocate (map%buckets)
        map%buckets => new_buckets
        map%size = new_size
    end subroutine resize_hashmap

    !> AUTHOR_AARON_SCHROEDER
    !| Doubles the buckets of a set, up to MAX_BUCKETS, by moving every node to its bucket in the
    !| new table: no key is copied, and no node allocated or freed. If the new bucket array cannot
    !| be allocated, the set is left as it was, with ERR_ALLOC_FAIL.
    subroutine resize_hashset(set, ierr)
        type(hashset_type), intent(inout) :: set
            !! set to resize
        integer(int32), intent(inout) :: ierr
            !! Error code

        type(hashset_node_type), pointer :: new_buckets(:), node, next_node
        integer(int32) :: i_bucket, new_size, new_idx, alloc_stat

        if (set%size >= MAX_BUCKETS) return
        new_size = 2*set%size
        if (DEBUG) print *, "Resizing hashset from ", set%size, " to ", new_size

        allocate (new_buckets(new_size), stat=alloc_stat)
        call check_io_stat(alloc_stat, ierr)
        if (is_err(ierr)) return
        do i_bucket = 1, set%size
            node => set%buckets(i_bucket)%next
            do while (associated(node))
                next_node => node%next
                new_idx = xxh3_hash_fortran(node%key, new_size)
                node%next => new_buckets(new_idx)%next
                new_buckets(new_idx)%next => node
                node => next_node
            end do
        end do

        deallocate (set%buckets)
        set%buckets => new_buckets
        set%size = new_size
    end subroutine resize_hashset

end module f42_xxh3_hashmap
