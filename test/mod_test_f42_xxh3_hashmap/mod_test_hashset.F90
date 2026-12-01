!> The `hashset_type` cases: create, put, membership and destroy. The set shares the map's sizing
!| and growth rules (see `mod_test_hashmap`), so its size cases are fewer. `hashset_put` refuses a
!| key the set already holds with ERR_INVALID_INPUT and no argument position.
module mod_test_hashset
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use f42_xxh3_hashmap, only: hashset_type, hashset_create, hashset_destroy, hashset_put, is_in_hashset, &
                                HASHMAP_MAX_INITIAL_SIZE
    use tox_errors, only: ERR_OK, ERR_INVALID_INPUT, ERR_POINTER_NULL, is_err
    use test_suite, only: test_case
    use mod_test_f42_xxh3_hashmap_fixtures, only: COLLIDING_1, COLLIDING_2, COLLIDING_3, COLLIDING_4, &
                                                  BUCKET_ONE_1, BUCKET_ONE_2, numbered_key, count_used_buckets
    implicit none
    private
    public :: get_all_tests_hashset

contains

    !> Every case of the hashset.
    function get_all_tests_hashset() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(13))
        all_tests(1) = test_case("test_hashset_create_sizes", test_hashset_create_sizes)
        all_tests(2) = test_case("test_hashset_create_initial_size_bounds", test_hashset_create_initial_size_bounds)
        all_tests(3) = test_case("test_hashset_put_and_is_in", test_hashset_put_and_is_in)
        all_tests(4) = test_case("test_hashset_duplicate_refused", test_hashset_duplicate_refused)
        all_tests(5) = test_case("test_hashset_distinct_keys", test_hashset_distinct_keys)
        all_tests(6) = test_case("test_hashset_empty_key", test_hashset_empty_key)
        all_tests(7) = test_case("test_hashset_long_keys", test_hashset_long_keys)
        all_tests(8) = test_case("test_hashset_collisions", test_hashset_collisions)
        all_tests(9) = test_case("test_hashset_growth_threshold", test_hashset_growth_threshold)
        all_tests(10) = test_case("test_hashset_growth_keeps_every_key", test_hashset_growth_keeps_every_key)
        all_tests(11) = test_case("test_hashset_growth_with_collisions", test_hashset_growth_with_collisions)
        all_tests(12) = test_case("test_hashset_lifecycle", test_hashset_lifecycle)
        all_tests(13) = test_case("test_hashset_uncreated_and_destroyed", test_hashset_uncreated_and_destroyed)
    end function get_all_tests_hashset

    !> Creates `set` for `initial_size` keys, or the default without it, and checks that the
    !| create succeeds.
    subroutine create_ok(set, msg, initial_size)
        type(hashset_type), intent(inout) :: set
        character(*), intent(in) :: msg
        integer(int32), intent(in), optional :: initial_size
        integer(int32) :: ierr

        call hashset_create(set, initial_size, ierr)
        call assert_err(ierr, ERR_OK, msg)
    end subroutine create_ok

    !> Asks for a set for `n_keys` keys and checks that it is refused, naming `initial_size`, and
    !| that the set has no table.
    subroutine check_refused_size(n_keys, msg)
        integer(int32), intent(in) :: n_keys
        character(*), intent(in) :: msg
        type(hashset_type) :: set
        integer(int32) :: ierr

        call hashset_create(set, n_keys, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, msg, 2_int32)
        call assert_equal_int(set%size, 0_int32, msg//": size")
        call assert_false(associated(set%buckets), msg//": no table (white box)")
    end subroutine check_refused_size

    !> Puts `key`, which the set must not hold yet, and checks that the put succeeds.
    subroutine put_new(set, key, msg)
        type(hashset_type), intent(inout) :: set
        character(*), intent(in) :: key, msg
        integer(int32) :: ierr

        call hashset_put(set, key, ierr)
        call assert_err(ierr, ERR_OK, msg//": put")
    end subroutine put_new

    !> Puts `key`, which the set holds already, and checks that it is refused and the count stays.
    subroutine put_duplicate(set, key, msg)
        type(hashset_type), intent(inout) :: set
        character(*), intent(in) :: key, msg
        integer(int32) :: ierr, count_before

        count_before = set%count
        call hashset_put(set, key, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, msg//": refused", 0_int32)
        call assert_equal_int(set%count, count_before, msg//": count unchanged")
    end subroutine put_duplicate

    !> Puts the keys `prefix<i>` for i = first..last and returns how many puts did not succeed.
    function put_numbered(set, prefix, first, last) result(n_failed)
        type(hashset_type), intent(inout) :: set
        character(*), intent(in) :: prefix
        integer(int32), intent(in) :: first, last
        integer(int32) :: n_failed
        integer(int32) :: i_key, ierr

        n_failed = 0
        do i_key = first, last
            call hashset_put(set, numbered_key(prefix, i_key), ierr)
            if (is_err(ierr)) n_failed = n_failed + 1
        end do
    end function put_numbered

    !> How many of the keys `prefix<i>`, i = first..last, are not members.
    function count_missing_numbered(set, prefix, first, last) result(n_missing)
        type(hashset_type), intent(in) :: set
        character(*), intent(in) :: prefix
        integer(int32), intent(in) :: first, last
        integer(int32) :: n_missing
        integer(int32) :: i_key

        n_missing = 0
        do i_key = first, last
            if (.not. is_in_hashset(set, numbered_key(prefix, i_key))) n_missing = n_missing + 1
        end do
    end function count_missing_numbered

    !> Creates a set for `n_keys` keys and checks its bucket count.
    subroutine check_created_size(n_keys, expected_size, msg)
        integer(int32), intent(in) :: n_keys, expected_size
        character(*), intent(in) :: msg
        type(hashset_type) :: set

        call create_ok(set, msg//": create", n_keys)
        call assert_equal_int(set%size, expected_size, msg//": size")
        call assert_equal_int(set%count, 0_int32, msg//": count")
        call hashset_destroy(set)
    end subroutine check_created_size

    !> The default 1024 buckets, and both sides of the 128 floor: 96 keys need 4*96/3 = 128
    !| buckets exactly, 97 need 129.3, so 256. The sizing is the map's, which tests it in full.
    subroutine test_hashset_create_sizes()
        type(hashset_type) :: set

        call create_ok(set, "create")
        call assert_equal_int(set%size, 1024_int32, "default: size")
        call assert_equal_int(set%count, 0_int32, "default: count")
        call assert_false(is_in_hashset(set, 'a'), "default: is_in on the empty set")
        call hashset_destroy(set)
        call check_created_size(96_int32, 128_int32, "96 keys")
        call check_created_size(97_int32, 256_int32, "97 keys")
    end subroutine test_hashset_create_sizes

    !> Both sides of both bounds of `initial_size`, as the map's: 0 gives 128 buckets; -1, one key
    !| more than HASHMAP_MAX_INITIAL_SIZE and huge are refused, naming argument 2; a refused create
    !| leaves the set without a table, even one that held keys before.
    subroutine test_hashset_create_initial_size_bounds()
        type(hashset_type) :: set
        integer(int32) :: ierr

        call check_created_size(0_int32, 128_int32, "0 keys")
        call check_refused_size(-1_int32, "-1 keys")
        call check_refused_size(HASHMAP_MAX_INITIAL_SIZE + 1_int32, "one key more than the largest")
        call check_refused_size(huge(1_int32), "huge keys")

        call create_ok(set, "create")
        call put_new(set, 'a', "a")
        call hashset_create(set, -1_int32, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "refused over a set holding a key", 2_int32)
        call assert_equal_int(set%size, 0_int32, "refused over a set holding a key: size")
        call assert_false(is_in_hashset(set, 'a'), "refused over a set holding a key: the old key")
        call hashset_put(set, 'a', ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "refused over a set holding a key: a put", 1_int32)
    end subroutine test_hashset_create_initial_size_bounds

    !> Three keys go in, each put succeeding on its own; all are members, and a key they are a
    !| prefix of is not.
    subroutine test_hashset_put_and_is_in()
        type(hashset_type) :: set

        call create_ok(set, "create")
        call put_new(set, 'g1', "g1")
        call put_new(set, 'g2', "g2")
        call put_new(set, 'g3', "g3")
        call assert_equal_int(set%count, 3_int32, "count")
        call assert_true(is_in_hashset(set, 'g1'), "g1 is in")
        call assert_true(is_in_hashset(set, 'g2'), "g2 is in")
        call assert_true(is_in_hashset(set, 'g3'), "g3 is in")
        call assert_false(is_in_hashset(set, 'g10'), "g10 is not")
        call hashset_destroy(set)
    end subroutine test_hashset_put_and_is_in

    !> A key put twice is refused, with trailing blanks too, and stays a member; the next new key
    !| goes in, since every put starts from OK.
    subroutine test_hashset_duplicate_refused()
        type(hashset_type) :: set

        call create_ok(set, "create")
        call put_new(set, 'a', "a")
        call put_duplicate(set, 'a', "a again")
        call put_duplicate(set, 'a  ', "a with trailing blanks")
        call assert_true(is_in_hashset(set, 'a'), "a is still in")
        call put_new(set, 'b', "b after a refused put")
        call assert_equal_int(set%count, 2_int32, "count")
        call hashset_destroy(set)
    end subroutine test_hashset_duplicate_refused

    !> A leading blank, case and a trailing tab make keys of their own.
    subroutine test_hashset_distinct_keys()
        type(hashset_type) :: set

        call create_ok(set, "create")
        call put_new(set, 'a', "a")
        call put_new(set, ' a', "a leading blank")
        call put_new(set, 'A', "upper case")
        call put_new(set, 'a'//char(9), "a trailing tab")
        call assert_equal_int(set%count, 4_int32, "count")
        call hashset_destroy(set)
    end subroutine test_hashset_distinct_keys

    !> The empty key is a key, the same as an all-blank one. It shares bucket 1 with BUCKET_ONE_1,
    !| and both are members on that chain; BUCKET_ONE_2, which would go there too, is not.
    subroutine test_hashset_empty_key()
        type(hashset_type) :: set

        call create_ok(set, "create", 1_int32)
        call put_new(set, '', "''")
        call put_duplicate(set, ' ', "' ' after ''")
        call assert_true(is_in_hashset(set, ''), "'' is in")
        call assert_true(is_in_hashset(set, '   '), "'   ' is in")
        call put_new(set, BUCKET_ONE_1, BUCKET_ONE_1)
        call assert_equal_int(count_used_buckets(set), 1_int32, "precondition: one chain (white box)")
        call assert_true(associated(set%buckets(1)%next), "precondition: the chain is bucket 1 (white box)")
        call assert_true(is_in_hashset(set, ''), "'' on the chain")
        call assert_true(is_in_hashset(set, BUCKET_ONE_1), BUCKET_ONE_1//" on the chain")
        call assert_false(is_in_hashset(set, BUCKET_ONE_2), BUCKET_ONE_2//" missing from the chain")
        call hashset_destroy(set)
    end subroutine test_hashset_empty_key

    !> Keys of 100000 characters that differ only in their last, or only in their first, character
    !| are four keys.
    subroutine test_hashset_long_keys()
        type(hashset_type) :: set
        character(len=:), allocatable :: last_1, last_2, first_1, first_2

        last_1 = repeat('x', 99999)//'1'
        last_2 = repeat('x', 99999)//'2'
        first_1 = '1'//repeat('x', 99999)
        first_2 = '2'//repeat('x', 99999)
        call create_ok(set, "create")
        call put_new(set, last_1, "x...x1")
        call put_new(set, last_2, "x...x2")
        call put_new(set, first_1, "1x...x")
        call put_new(set, first_2, "2x...x")
        call put_duplicate(set, last_2, "x...x2 again")
        call assert_equal_int(set%count, 4_int32, "count")
        call hashset_destroy(set)
    end subroutine test_hashset_long_keys

    !> Three keys on one chain: a second put of the head (the last put), the middle or the tail is
    !| refused, and a fourth key of the same bucket is not a member.
    subroutine test_hashset_collisions()
        type(hashset_type) :: set

        call create_ok(set, "create", 1_int32)
        call put_new(set, COLLIDING_1, COLLIDING_1)
        call put_new(set, COLLIDING_2, COLLIDING_2)
        call put_new(set, COLLIDING_3, COLLIDING_3)
        call assert_equal_int(set%size, 128_int32, "precondition: size")
        call assert_equal_int(count_used_buckets(set), 1_int32, "precondition: one chain (white box)")
        call put_duplicate(set, COLLIDING_3, "the head")
        call put_duplicate(set, COLLIDING_2, "the middle")
        call put_duplicate(set, COLLIDING_1, "the tail")
        call assert_false(is_in_hashset(set, COLLIDING_4), "a missing key of the same bucket")
        call hashset_destroy(set)
    end subroutine test_hashset_collisions

    !> The growth threshold, on both sides, as the map's: 97 new keys leave 128 buckets, a refused
    !| duplicate never grows the set, the 98th new key doubles it to 256 and the 194th to 512.
    subroutine test_hashset_growth_threshold()
        type(hashset_type) :: set

        call create_ok(set, "create", 1_int32)
        call assert_equal_int(put_numbered(set, 'g', 1_int32, 97_int32), 0_int32, "97 keys: failed puts")
        call assert_equal_int(set%size, 128_int32, "97 keys: size")
        call put_duplicate(set, 'g1', "a duplicate")
        call assert_equal_int(set%size, 128_int32, "a duplicate: size")
        call assert_equal_int(put_numbered(set, 'g', 98_int32, 98_int32), 0_int32, "98 keys: failed puts")
        call assert_equal_int(set%size, 256_int32, "98 keys: size")
        call assert_equal_int(put_numbered(set, 'g', 99_int32, 193_int32), 0_int32, "193 keys: failed puts")
        call assert_equal_int(set%size, 256_int32, "193 keys: size")
        call assert_equal_int(put_numbered(set, 'g', 194_int32, 194_int32), 0_int32, "194 keys: failed puts")
        call assert_equal_int(set%size, 512_int32, "194 keys: size")
        call assert_equal_int(set%count, 194_int32, "194 keys: count")
        call assert_equal_int(count_missing_numbered(set, 'g', 1_int32, 194_int32), 0_int32, "missing keys")
        call hashset_destroy(set)
    end subroutine test_hashset_growth_threshold

    !> 4000 keys in a default set, which doubles three times to 8192 buckets (see the map's case):
    !| every put succeeds, every key is a member, and a duplicate after the growth is refused.
    subroutine test_hashset_growth_keeps_every_key()
        type(hashset_type) :: set

        call create_ok(set, "create")
        call assert_equal_int(put_numbered(set, 'g', 1_int32, 4000_int32), 0_int32, "failed puts")
        call assert_equal_int(set%size, 8192_int32, "size")
        call assert_equal_int(set%count, 4000_int32, "count")
        call assert_equal_int(count_missing_numbered(set, 'g', 1_int32, 4000_int32), 0_int32, "missing keys")
        call assert_false(is_in_hashset(set, 'g4001'), "a key never put")
        call put_duplicate(set, 'g1', "a duplicate after the growth")
        call hashset_destroy(set)
    end subroutine test_hashset_growth_keeps_every_key

    !> A chain of four moves whole: the four colliding keys, then 116 more keys, so the 98th
    !| doubles the set. All 120 stay members.
    subroutine test_hashset_growth_with_collisions()
        type(hashset_type) :: set

        call create_ok(set, "create", 1_int32)
        call put_new(set, COLLIDING_1, COLLIDING_1)
        call put_new(set, COLLIDING_2, COLLIDING_2)
        call put_new(set, COLLIDING_3, COLLIDING_3)
        call put_new(set, COLLIDING_4, COLLIDING_4)
        call assert_equal_int(count_used_buckets(set), 1_int32, "precondition: one chain (white box)")
        call assert_equal_int(put_numbered(set, 'g', 1_int32, 116_int32), 0_int32, "failed puts")
        call assert_equal_int(set%size, 256_int32, "size")
        call assert_equal_int(set%count, 120_int32, "count")
        call assert_true(is_in_hashset(set, COLLIDING_1), COLLIDING_1)
        call assert_true(is_in_hashset(set, COLLIDING_2), COLLIDING_2)
        call assert_true(is_in_hashset(set, COLLIDING_3), COLLIDING_3)
        call assert_true(is_in_hashset(set, COLLIDING_4), COLLIDING_4)
        call assert_equal_int(count_missing_numbered(set, 'g', 1_int32, 116_int32), 0_int32, "missing keys")
        call hashset_destroy(set)
    end subroutine test_hashset_growth_with_collisions

    !> Destroy empties a set, twice is harmless, and so is destroying a set never created. A set
    !| created again, after a destroy or while it holds keys, starts empty.
    subroutine test_hashset_lifecycle()
        type(hashset_type) :: set, never_created

        call create_ok(set, "create")
        call put_new(set, 'a', "a")
        call hashset_destroy(set)
        call assert_equal_int(set%size, 0_int32, "destroyed: size")
        call assert_equal_int(set%count, 0_int32, "destroyed: count")
        call hashset_destroy(set)
        call assert_equal_int(set%size, 0_int32, "destroyed twice: size")
        call hashset_destroy(never_created)
        call assert_equal_int(never_created%size, 0_int32, "destroyed without a create: size")

        call create_ok(set, "create")
        call assert_equal_int(set%size, 1024_int32, "created after destroy: size")
        call assert_false(is_in_hashset(set, 'a'), "created after destroy: the old key")
        call put_new(set, 'a', "created after destroy: a")

        call create_ok(set, "create", 1_int32)
        call assert_equal_int(set%size, 128_int32, "created while holding a key: size")
        call assert_equal_int(set%count, 0_int32, "created while holding a key: count")
        call assert_false(is_in_hashset(set, 'a'), "created while holding a key: the old key")
        call hashset_destroy(set)
    end subroutine test_hashset_lifecycle

    !> A set never created, and one destroyed, has no table: is_in finds nothing, and a put is
    !| refused with ERR_POINTER_NULL, naming the set, and leaves it as it was.
    subroutine test_hashset_uncreated_and_destroyed()
        type(hashset_type) :: never_created, destroyed
        integer(int32) :: ierr

        call assert_false(is_in_hashset(never_created, 'a'), "never created: is_in")
        call hashset_put(never_created, 'a', ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "never created: put", 1_int32)
        call assert_equal_int(never_created%size, 0_int32, "never created: size after the put")
        call assert_equal_int(never_created%count, 0_int32, "never created: count after the put")

        call create_ok(destroyed, "create")
        call put_new(destroyed, 'a', "before the destroy")
        call hashset_destroy(destroyed)
        call assert_false(is_in_hashset(destroyed, 'a'), "destroyed: is_in")
        call hashset_put(destroyed, 'a', ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "destroyed: put", 1_int32)
        call assert_equal_int(destroyed%count, 0_int32, "destroyed: count after the put")
    end subroutine test_hashset_uncreated_and_destroyed
end module mod_test_hashset
