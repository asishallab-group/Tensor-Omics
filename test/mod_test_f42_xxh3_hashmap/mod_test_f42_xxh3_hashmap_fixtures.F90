!> What the children of the `f42_xxh3_hashmap` suite share: keys whose buckets are known, numbered
!| keys, and the one white-box helper, the count of the buckets in use.
!|
!| A key goes to bucket `iand(h, n_buckets - 1) + 1`, where `h` is XXH3_64bits of the key without
!| its trailing blanks, and an empty or all-blank key gets `h = 0`. The keys below were found by a
!| search over the system libxxhash's XXH3_64bits, outside the repository. Every case that relies
!| on where they land asserts it first, with `count_used_buckets`, so a different hash shows as a
!| failed precondition rather than as a case that silently stops testing a chain.
module mod_test_f42_xxh3_hashmap_fixtures
    use, intrinsic :: iso_fortran_env, only: int32
    use f42_xxh3_hashmap, only: hashmap_type, hashset_type
    implicit none
    private
    public :: NOT_FOUND, COLLIDING_1, COLLIDING_2, COLLIDING_3, COLLIDING_4, BUCKET_ONE_1, BUCKET_ONE_2
    public :: numbered_key, count_used_buckets

    !> What `hashmap_get` returns for a key the map does not hold.
    integer(int32), parameter :: NOT_FOUND = -1_int32

    !> Four keys whose hashes agree in the low 12 bits (1538), so they share one bucket in every
    !| table of 128 to 4096 buckets: bucket 3 of 128.
    character(*), parameter :: COLLIDING_1 = 'c1', COLLIDING_2 = 'c139', COLLIDING_3 = 'c2538', COLLIDING_4 = 'c2781'

    !> Two keys whose hashes have the low 12 bits 0, so they share bucket 1 with the empty key in
    !| every table of 128 to 4096 buckets.
    character(*), parameter :: BUCKET_ONE_1 = 'e5220', BUCKET_ONE_2 = 'e5320'

    !> How many buckets of a map or a set head a chain (white box: reads the public components).
    interface count_used_buckets
        module procedure count_used_buckets_map, count_used_buckets_set
    end interface count_used_buckets

contains

    !> The key `prefix` followed by the decimal digits of `i_key`, without blanks: `g7`, `g1000`.
    function numbered_key(prefix, i_key) result(key)
        character(*), intent(in) :: prefix
        integer(int32), intent(in) :: i_key
        character(len=:), allocatable :: key
        character(len=11) :: digits

        write (digits, '(i0)') i_key
        key = prefix//trim(digits)
    end function numbered_key

    !> How many buckets of `map` head a chain.
    function count_used_buckets_map(map) result(n_used)
        type(hashmap_type), intent(in) :: map
        integer(int32) :: n_used
        integer(int32) :: i_bucket

        n_used = 0
        do i_bucket = 1, map%size
            if (associated(map%buckets(i_bucket)%next)) n_used = n_used + 1
        end do
    end function count_used_buckets_map

    !> How many buckets of `set` head a chain.
    function count_used_buckets_set(set) result(n_used)
        type(hashset_type), intent(in) :: set
        integer(int32) :: n_used
        integer(int32) :: i_bucket

        n_used = 0
        do i_bucket = 1, set%size
            if (associated(set%buckets(i_bucket)%next)) n_used = n_used + 1
        end do
    end function count_used_buckets_set
end module mod_test_f42_xxh3_hashmap_fixtures
