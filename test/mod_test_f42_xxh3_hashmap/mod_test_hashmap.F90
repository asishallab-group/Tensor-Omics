!> The `hashmap_type` cases: create, put, get and destroy, black box except where a case says
!| "white box". The bucket count for `n` expected keys is derived by hand from the documented rule:
!| the smallest power of two of at least 4n/3 buckets, and at least 128, so that a map created for
!| n keys holds them at a load of at most three quarters. A map grows when a put adds a key to a
!| map already more than three quarters full.
module mod_test_hashmap
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use f42_xxh3_hashmap, only: hashmap_type, hashmap_create, hashmap_destroy, hashmap_put, hashmap_get, &
                                HASHMAP_MAX_INITIAL_SIZE, HASHMAP_KEY_NOT_FOUND
    use tox_errors, only: ERR_OK, ERR_INVALID_INPUT, ERR_POINTER_NULL, is_err
    use test_suite, only: test_case
    use mod_test_f42_xxh3_hashmap_fixtures, only: COLLIDING_1, COLLIDING_2, COLLIDING_3, COLLIDING_4, &
                                                  BUCKET_ONE_1, BUCKET_ONE_2, numbered_key, count_used_buckets
    implicit none
    private
    public :: get_all_tests_hashmap

contains

    !> Every case of the hashmap.
    function get_all_tests_hashmap() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(19))
        all_tests(1) = test_case("test_hashmap_create_default_size", test_hashmap_create_default_size)
        all_tests(2) = test_case("test_hashmap_create_initial_size_floor", test_hashmap_create_initial_size_floor)
        all_tests(3) = test_case("test_hashmap_create_initial_size_powers", test_hashmap_create_initial_size_powers)
        all_tests(4) = test_case("test_hashmap_create_initial_size_bounds", test_hashmap_create_initial_size_bounds)
        all_tests(5) = test_case("test_hashmap_presized_never_grows", test_hashmap_presized_never_grows)
        all_tests(6) = test_case("test_hashmap_put_get_values", test_hashmap_put_get_values)
        all_tests(7) = test_case("test_hashmap_put_updates_existing", test_hashmap_put_updates_existing)
        all_tests(8) = test_case("test_hashmap_get_missing_key", test_hashmap_get_missing_key)
        all_tests(9) = test_case("test_hashmap_stored_not_found_value", test_hashmap_stored_not_found_value)
        all_tests(10) = test_case("test_hashmap_trailing_blanks", test_hashmap_trailing_blanks)
        all_tests(11) = test_case("test_hashmap_empty_key", test_hashmap_empty_key)
        all_tests(12) = test_case("test_hashmap_long_keys", test_hashmap_long_keys)
        all_tests(13) = test_case("test_hashmap_collisions", test_hashmap_collisions)
        all_tests(14) = test_case("test_hashmap_growth_threshold", test_hashmap_growth_threshold)
        all_tests(15) = test_case("test_hashmap_growth_keeps_every_key", test_hashmap_growth_keeps_every_key)
        all_tests(16) = test_case("test_hashmap_growth_with_collisions", test_hashmap_growth_with_collisions)
        all_tests(17) = test_case("test_hashmap_lifecycle", test_hashmap_lifecycle)
        all_tests(18) = test_case("test_hashmap_uncreated_and_destroyed", test_hashmap_uncreated_and_destroyed)
        all_tests(19) = test_case("test_hashmap_spreads_keys", test_hashmap_spreads_keys)
    end function get_all_tests_hashmap

    !> Creates `map` for `initial_size` keys, or the default without it, and checks that the
    !| create succeeds.
    subroutine create_ok(map, msg, initial_size)
        type(hashmap_type), intent(inout) :: map
        character(*), intent(in) :: msg
        integer(int32), intent(in), optional :: initial_size
        integer(int32) :: ierr

        call hashmap_create(map, initial_size, ierr)
        call assert_err(ierr, ERR_OK, msg)
    end subroutine create_ok

    !> Puts `key` with `value` and checks that the put succeeds.
    subroutine put_ok(map, key, value)
        type(hashmap_type), intent(inout) :: map
        character(*), intent(in) :: key
        integer(int32), intent(in) :: value
        integer(int32) :: ierr

        call hashmap_put(map, key, value, ierr)
        call assert_err(ierr, ERR_OK, "put "//key(1:min(len(key), 16)))
    end subroutine put_ok

    !> Puts the keys `prefix<i>` for i = first..last, each with the value i, and returns how many
    !| puts did not succeed.
    function put_numbered(map, prefix, first, last) result(n_failed)
        type(hashmap_type), intent(inout) :: map
        character(*), intent(in) :: prefix
        integer(int32), intent(in) :: first, last
        integer(int32) :: n_failed
        integer(int32) :: i_key, ierr

        n_failed = 0
        do i_key = first, last
            call hashmap_put(map, numbered_key(prefix, i_key), i_key, ierr)
            if (is_err(ierr)) n_failed = n_failed + 1
        end do
    end function put_numbered

    !> How many of the keys `prefix<i>`, i = first..last, do not give back the value i.
    function count_wrong_numbered(map, prefix, first, last) result(n_wrong)
        type(hashmap_type), intent(in) :: map
        character(*), intent(in) :: prefix
        integer(int32), intent(in) :: first, last
        integer(int32) :: n_wrong
        integer(int32) :: i_key

        n_wrong = 0
        do i_key = first, last
            if (hashmap_get(map, numbered_key(prefix, i_key)) /= i_key) n_wrong = n_wrong + 1
        end do
    end function count_wrong_numbered

    !> Creates a map for `n_keys` keys and checks its bucket count.
    subroutine check_created_size(n_keys, expected_size, msg)
        integer(int32), intent(in) :: n_keys, expected_size
        character(*), intent(in) :: msg
        type(hashmap_type) :: map

        call create_ok(map, msg//": create", n_keys)
        call assert_equal_int(map%size, expected_size, msg//": size")
        call assert_equal_int(map%count, 0_int32, msg//": count")
        call hashmap_destroy(map)
    end subroutine check_created_size

    !> Asks for a map for `n_keys` keys and checks that it is refused, naming `initial_size`, and
    !| that the map has no table.
    subroutine check_refused_size(n_keys, msg)
        integer(int32), intent(in) :: n_keys
        character(*), intent(in) :: msg
        type(hashmap_type) :: map
        integer(int32) :: ierr

        call hashmap_create(map, n_keys, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, msg, 2_int32)
        call assert_equal_int(map%size, 0_int32, msg//": size")
        call assert_false(associated(map%buckets), msg//": no table (white box)")
    end subroutine check_refused_size

    !> Without a size, a map has the documented 1024 buckets and no key.
    subroutine test_hashmap_create_default_size()
        type(hashmap_type) :: map

        call create_ok(map, "create")
        call assert_equal_int(map%size, 1024_int32, "default: size")
        call assert_equal_int(map%count, 0_int32, "default: count")
        call assert_equal_int(hashmap_get(map, 'a'), HASHMAP_KEY_NOT_FOUND, "default: get on the empty map")
        call hashmap_destroy(map)
    end subroutine test_hashmap_create_default_size

    !> The floor: 96 keys need 4*96/3 = 128 buckets exactly, the floor itself; 97 need 129.3, so
    !| 256; 1 key would need 2, which the floor lifts to 128.
    subroutine test_hashmap_create_initial_size_floor()
        call check_created_size(96_int32, 128_int32, "96 keys")
        call check_created_size(97_int32, 256_int32, "97 keys")
        call check_created_size(1_int32, 128_int32, "1 key")
    end subroutine test_hashmap_create_initial_size_floor

    !> Both sides of a power of two above the floor: 768 keys need 4*768/3 = 1024 buckets exactly,
    !| 769 need 1025.3, so 2048.
    subroutine test_hashmap_create_initial_size_powers()
        call check_created_size(768_int32, 1024_int32, "768 keys")
        call check_created_size(769_int32, 2048_int32, "769 keys")
    end subroutine test_hashmap_create_initial_size_powers

    !> Both sides of both bounds of `initial_size`. 0 is the last valid size at the bottom, and -1
    !| is refused, naming argument 2. At the top, 805306368 = 3*2**28 keys need 4/3 of that,
    !| exactly 2**30 buckets, the largest power of two of int32; that bound is checked against its
    !| named constant, not created, since it takes tens of GiB. One more key, and huge, are refused. A
    !| refused create leaves the map without a table, even one that held keys before.
    subroutine test_hashmap_create_initial_size_bounds()
        type(hashmap_type) :: map
        integer(int32) :: ierr

        call check_created_size(0_int32, 128_int32, "0 keys")
        call assert_equal_int(HASHMAP_MAX_INITIAL_SIZE, 805306368_int32, "the largest initial_size")
        call check_refused_size(-1_int32, "-1 keys")
        call check_refused_size(805306369_int32, "805306369 keys")
        call check_refused_size(huge(1_int32), "huge keys")

        call create_ok(map, "create")
        call put_ok(map, 'a', 1_int32)
        call hashmap_create(map, -1_int32, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "refused over a map holding a key", 2_int32)
        call assert_equal_int(map%size, 0_int32, "refused over a map holding a key: size")
        call assert_equal_int(map%count, 0_int32, "refused over a map holding a key: count")
        call assert_equal_int(hashmap_get(map, 'a'), HASHMAP_KEY_NOT_FOUND, "refused over a map holding a key: the old key")
        call hashmap_put(map, 'a', 2_int32, ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "refused over a map holding a key: a put", 1_int32)
    end subroutine test_hashmap_create_initial_size_bounds

    !> A map created for n keys takes n distinct keys without growing (the callers in tox_data rely
    !| on it), at the four sizes above: the last put sees n - 1 keys, at most three quarters of the
    !| buckets.
    subroutine test_hashmap_presized_never_grows()
        integer(int32) :: n_keys_list(4), i_size, n_keys, created_size
        type(hashmap_type) :: map
        character(len=16) :: label

        n_keys_list = [96_int32, 97_int32, 768_int32, 769_int32]
        do i_size = 1, size(n_keys_list)
            n_keys = n_keys_list(i_size)
            write (label, '(i0, a)') n_keys, ' keys'
            call create_ok(map, "create", n_keys)
            created_size = map%size
            call assert_equal_int(put_numbered(map, 'g', 1_int32, n_keys), 0_int32, "failed puts")
            call assert_equal_int(map%size, created_size, trim(label)//": size after the puts")
            call assert_equal_int(map%count, n_keys, trim(label)//": count")
            call assert_equal_int(count_wrong_numbered(map, 'g', 1_int32, n_keys), 0_int32, trim(label)//": wrong gets")
            call hashmap_destroy(map)
        end do
    end subroutine test_hashmap_presized_never_grows

    !> Values come back exactly, the extremes of int32 included.
    subroutine test_hashmap_put_get_values()
        type(hashmap_type) :: map

        call create_ok(map, "create")
        call put_ok(map, 'zero', 0_int32)
        call put_ok(map, 'one', 1_int32)
        call put_ok(map, 'huge', huge(1_int32))
        call put_ok(map, 'minus huge', -huge(1_int32))
        call assert_equal_int(hashmap_get(map, 'zero'), 0_int32, "zero")
        call assert_equal_int(hashmap_get(map, 'one'), 1_int32, "one")
        call assert_equal_int(hashmap_get(map, 'huge'), huge(1_int32), "huge")
        call assert_equal_int(hashmap_get(map, 'minus huge'), -huge(1_int32), "minus huge")
        call assert_equal_int(map%count, 4_int32, "count")
        call hashmap_destroy(map)
    end subroutine test_hashmap_put_get_values

    !> A second put of a key replaces its value and adds no key.
    subroutine test_hashmap_put_updates_existing()
        type(hashmap_type) :: map

        call create_ok(map, "create")
        call put_ok(map, 'a', 1_int32)
        call put_ok(map, 'a', 2_int32)
        call assert_equal_int(hashmap_get(map, 'a'), 2_int32, "the second value")
        call assert_equal_int(map%count, 1_int32, "count")
        call hashmap_destroy(map)
    end subroutine test_hashmap_put_updates_existing

    !> A missing key is not found, in an empty map and beside keys it is a prefix of or extends.
    subroutine test_hashmap_get_missing_key()
        type(hashmap_type) :: map

        call create_ok(map, "create")
        call assert_equal_int(hashmap_get(map, 'g1'), HASHMAP_KEY_NOT_FOUND, "empty map")
        call put_ok(map, 'g1', 1_int32)
        call assert_equal_int(hashmap_get(map, 'g10'), HASHMAP_KEY_NOT_FOUND, "g10 beside g1")
        call assert_equal_int(hashmap_get(map, 'g'), HASHMAP_KEY_NOT_FOUND, "g beside g1")
        call assert_equal_int(hashmap_get(map, 'g1'), 1_int32, "g1 itself")
        call hashmap_destroy(map)
    end subroutine test_hashmap_get_missing_key

    !> The not-found value is -1, as decided, and a stored -1 cannot be told from a missing key, as
    !| documented; any other negative value is found.
    subroutine test_hashmap_stored_not_found_value()
        type(hashmap_type) :: map

        call assert_equal_int(HASHMAP_KEY_NOT_FOUND, -1_int32, "the not-found value")
        call create_ok(map, "create")
        call put_ok(map, 'stored', HASHMAP_KEY_NOT_FOUND)
        call put_ok(map, 'minus two', -2_int32)
        call assert_equal_int(hashmap_get(map, 'stored'), HASHMAP_KEY_NOT_FOUND, "the stored not-found value")
        call assert_equal_int(hashmap_get(map, 'missing'), HASHMAP_KEY_NOT_FOUND, "a missing key")
        call assert_equal_int(hashmap_get(map, 'minus two'), -2_int32, "another negative value")
        call assert_equal_int(map%count, 2_int32, "count")
        call hashmap_destroy(map)
    end subroutine test_hashmap_stored_not_found_value

    !> Trailing blanks are not part of a key; leading blanks, case and a trailing tab are.
    subroutine test_hashmap_trailing_blanks()
        type(hashmap_type) :: map

        call create_ok(map, "create")
        call put_ok(map, 'a', 1_int32)
        call assert_equal_int(hashmap_get(map, 'a   '), 1_int32, "get with trailing blanks")
        call put_ok(map, 'a  ', 2_int32)
        call assert_equal_int(map%count, 1_int32, "a put with trailing blanks updates: count")
        call assert_equal_int(hashmap_get(map, 'a'), 2_int32, "a put with trailing blanks updates: value")
        call assert_equal_int(hashmap_get(map, ' a'), HASHMAP_KEY_NOT_FOUND, "a leading blank")
        call assert_equal_int(hashmap_get(map, 'A'), HASHMAP_KEY_NOT_FOUND, "upper case")
        call assert_equal_int(hashmap_get(map, 'a'//char(9)), HASHMAP_KEY_NOT_FOUND, "a trailing tab")
        call hashmap_destroy(map)
    end subroutine test_hashmap_trailing_blanks

    !> The empty key is a key, the same as an all-blank one. It shares bucket 1 with BUCKET_ONE_1,
    !| and both are found on that chain; BUCKET_ONE_2, which would go there too, is not.
    subroutine test_hashmap_empty_key()
        type(hashmap_type) :: map

        call create_ok(map, "create", 1_int32)
        call put_ok(map, '', 10_int32)
        call assert_equal_int(hashmap_get(map, ''), 10_int32, "get ''")
        call assert_equal_int(hashmap_get(map, '   '), 10_int32, "get '   '")
        call assert_equal_int(map%count, 1_int32, "count after ''")
        call put_ok(map, ' ', 11_int32)
        call assert_equal_int(map%count, 1_int32, "put ' ' updates: count")
        call assert_equal_int(hashmap_get(map, ''), 11_int32, "put ' ' updates: value")
        call put_ok(map, BUCKET_ONE_1, 12_int32)
        call assert_equal_int(count_used_buckets(map), 1_int32, "precondition: one chain (white box)")
        call assert_true(associated(map%buckets(1)%next), "precondition: the chain is bucket 1 (white box)")
        call assert_equal_int(hashmap_get(map, ''), 11_int32, "'' on the chain")
        call assert_equal_int(hashmap_get(map, BUCKET_ONE_1), 12_int32, BUCKET_ONE_1//" on the chain")
        call assert_equal_int(hashmap_get(map, BUCKET_ONE_2), HASHMAP_KEY_NOT_FOUND, BUCKET_ONE_2//" missing from the chain")
        call hashmap_destroy(map)
    end subroutine test_hashmap_empty_key

    !> Keys of 100000 characters that differ only in their last, or only in their first, character
    !| are four keys.
    subroutine test_hashmap_long_keys()
        type(hashmap_type) :: map
        character(len=:), allocatable :: last_1, last_2, first_1, first_2

        last_1 = repeat('x', 99999)//'1'
        last_2 = repeat('x', 99999)//'2'
        first_1 = '1'//repeat('x', 99999)
        first_2 = '2'//repeat('x', 99999)
        call create_ok(map, "create")
        call put_ok(map, last_1, 1_int32)
        call put_ok(map, last_2, 2_int32)
        call put_ok(map, first_1, 3_int32)
        call put_ok(map, first_2, 4_int32)
        call assert_equal_int(map%count, 4_int32, "count")
        call assert_equal_int(hashmap_get(map, last_1), 1_int32, "x...x1")
        call assert_equal_int(hashmap_get(map, last_2), 2_int32, "x...x2")
        call assert_equal_int(hashmap_get(map, first_1), 3_int32, "1x...x")
        call assert_equal_int(hashmap_get(map, first_2), 4_int32, "2x...x")
        call hashmap_destroy(map)
    end subroutine test_hashmap_long_keys

    !> Three keys on one chain: each is found, whether at the head (the last put, since a put
    !| prepends), in the middle or at the tail; updates there change one value each and add no key;
    !| and a fourth key of the same bucket is not found after the whole chain is searched.
    subroutine test_hashmap_collisions()
        type(hashmap_type) :: map

        call create_ok(map, "create", 1_int32)
        call put_ok(map, COLLIDING_1, 1_int32)
        call put_ok(map, COLLIDING_2, 2_int32)
        call put_ok(map, COLLIDING_3, 3_int32)
        call assert_equal_int(map%size, 128_int32, "precondition: size")
        call assert_equal_int(count_used_buckets(map), 1_int32, "precondition: one chain (white box)")
        call assert_equal_int(hashmap_get(map, COLLIDING_3), 3_int32, "the head")
        call assert_equal_int(hashmap_get(map, COLLIDING_2), 2_int32, "the middle")
        call assert_equal_int(hashmap_get(map, COLLIDING_1), 1_int32, "the tail")
        call put_ok(map, COLLIDING_1, 10_int32)
        call put_ok(map, COLLIDING_2, 20_int32)
        call assert_equal_int(map%count, 3_int32, "count after the updates")
        call assert_equal_int(hashmap_get(map, COLLIDING_1), 10_int32, "the updated tail")
        call assert_equal_int(hashmap_get(map, COLLIDING_2), 20_int32, "the updated middle")
        call assert_equal_int(hashmap_get(map, COLLIDING_3), 3_int32, "the head, not updated")
        call assert_equal_int(hashmap_get(map, COLLIDING_4), HASHMAP_KEY_NOT_FOUND, "a missing key of the same bucket")
        call hashmap_destroy(map)
    end subroutine test_hashmap_collisions

    !> The growth threshold, on both sides. A map of 128 buckets takes 97 new keys, the 97th put
    !| seeing 96 keys, three quarters of 128 and not more. An update adds no key and never grows the
    !| map, though it holds more than three quarters by then. The 98th new key sees 97 and doubles
    !| the map to 256 buckets; the 193rd sees 192 = 3/4 of 256, and the 194th doubles it to 512.
    subroutine test_hashmap_growth_threshold()
        type(hashmap_type) :: map

        call create_ok(map, "create", 1_int32)
        call assert_equal_int(put_numbered(map, 'g', 1_int32, 97_int32), 0_int32, "failed puts")
        call assert_equal_int(map%size, 128_int32, "97 keys: size")
        call put_ok(map, 'g1', 1_int32)
        call assert_equal_int(map%size, 128_int32, "an update: size")
        call assert_equal_int(map%count, 97_int32, "an update: count")
        call assert_equal_int(put_numbered(map, 'g', 98_int32, 98_int32), 0_int32, "failed puts")
        call assert_equal_int(map%size, 256_int32, "98 keys: size")
        call assert_equal_int(put_numbered(map, 'g', 99_int32, 193_int32), 0_int32, "failed puts")
        call assert_equal_int(map%size, 256_int32, "193 keys: size")
        call assert_equal_int(put_numbered(map, 'g', 194_int32, 194_int32), 0_int32, "failed puts")
        call assert_equal_int(map%size, 512_int32, "194 keys: size")
        call assert_equal_int(map%count, 194_int32, "194 keys: count")
        call assert_equal_int(count_wrong_numbered(map, 'g', 1_int32, 194_int32), 0_int32, "wrong gets")
        call hashmap_destroy(map)
    end subroutine test_hashmap_growth_threshold

    !> 4000 keys in a default map, which doubles three times: from 1024 buckets at the 770th key
    !| (769 > 768 = 3/4 of 1024), from 2048 at the 1538th and from 4096 at the 3074th, to 8192.
    !| Every key keeps its value, a missing key is still not found, and an update after the growth
    !| adds no key.
    subroutine test_hashmap_growth_keeps_every_key()
        type(hashmap_type) :: map

        call create_ok(map, "create")
        call assert_equal_int(put_numbered(map, 'g', 1_int32, 4000_int32), 0_int32, "failed puts")
        call assert_equal_int(map%size, 8192_int32, "size")
        call assert_equal_int(map%count, 4000_int32, "count")
        call assert_equal_int(count_wrong_numbered(map, 'g', 1_int32, 4000_int32), 0_int32, "wrong gets")
        call assert_equal_int(hashmap_get(map, 'g4001'), HASHMAP_KEY_NOT_FOUND, "a missing key")
        call put_ok(map, 'g1', -5_int32)
        call assert_equal_int(map%count, 4000_int32, "an update: count")
        call assert_equal_int(hashmap_get(map, 'g1'), -5_int32, "an update: value")
        call hashmap_destroy(map)
    end subroutine test_hashmap_growth_keeps_every_key

    !> A chain of four moves whole: the four colliding keys, which share a bucket at 128 and at 256
    !| buckets, then 116 more keys, so the 98th key doubles the map. All 120 keep their values.
    subroutine test_hashmap_growth_with_collisions()
        type(hashmap_type) :: map

        call create_ok(map, "create", 1_int32)
        call put_ok(map, COLLIDING_1, 1_int32)
        call put_ok(map, COLLIDING_2, 2_int32)
        call put_ok(map, COLLIDING_3, 3_int32)
        call put_ok(map, COLLIDING_4, 4_int32)
        call assert_equal_int(count_used_buckets(map), 1_int32, "precondition: one chain (white box)")
        call assert_equal_int(put_numbered(map, 'g', 1_int32, 116_int32), 0_int32, "failed puts")
        call assert_equal_int(map%size, 256_int32, "size")
        call assert_equal_int(map%count, 120_int32, "count")
        call assert_equal_int(hashmap_get(map, COLLIDING_1), 1_int32, COLLIDING_1)
        call assert_equal_int(hashmap_get(map, COLLIDING_2), 2_int32, COLLIDING_2)
        call assert_equal_int(hashmap_get(map, COLLIDING_3), 3_int32, COLLIDING_3)
        call assert_equal_int(hashmap_get(map, COLLIDING_4), 4_int32, COLLIDING_4)
        call assert_equal_int(count_wrong_numbered(map, 'g', 1_int32, 116_int32), 0_int32, "wrong gets")
        call hashmap_destroy(map)
    end subroutine test_hashmap_growth_with_collisions

    !> Destroy empties a map, twice is harmless, and so is destroying a map never created. A map
    !| created again, after a destroy or while it holds keys, starts empty.
    subroutine test_hashmap_lifecycle()
        type(hashmap_type) :: map, never_created

        call create_ok(map, "create")
        call put_ok(map, 'a', 1_int32)
        call hashmap_destroy(map)
        call assert_equal_int(map%size, 0_int32, "destroyed: size")
        call assert_equal_int(map%count, 0_int32, "destroyed: count")
        call hashmap_destroy(map)
        call assert_equal_int(map%size, 0_int32, "destroyed twice: size")
        call hashmap_destroy(never_created)
        call assert_equal_int(never_created%size, 0_int32, "destroyed without a create: size")

        call create_ok(map, "create")
        call assert_equal_int(map%size, 1024_int32, "created after destroy: size")
        call assert_equal_int(map%count, 0_int32, "created after destroy: count")
        call assert_equal_int(hashmap_get(map, 'a'), HASHMAP_KEY_NOT_FOUND, "created after destroy: the old key")
        call put_ok(map, 'a', 5_int32)
        call assert_equal_int(hashmap_get(map, 'a'), 5_int32, "created after destroy: a put")

        call create_ok(map, "create", 1_int32)
        call assert_equal_int(map%size, 128_int32, "created while holding a key: size")
        call assert_equal_int(map%count, 0_int32, "created while holding a key: count")
        call assert_equal_int(hashmap_get(map, 'a'), HASHMAP_KEY_NOT_FOUND, "created while holding a key: the old key")
        call hashmap_destroy(map)
    end subroutine test_hashmap_lifecycle

    !> A map never created, and one destroyed, has no table and holds no key: get finds nothing,
    !| and a put is refused with ERR_POINTER_NULL, naming the map, and leaves it as it was.
    subroutine test_hashmap_uncreated_and_destroyed()
        type(hashmap_type) :: never_created, destroyed
        integer(int32) :: ierr

        call assert_equal_int(hashmap_get(never_created, 'a'), HASHMAP_KEY_NOT_FOUND, "never created: get")
        call hashmap_put(never_created, 'a', 1_int32, ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "never created: put", 1_int32)
        call assert_equal_int(never_created%size, 0_int32, "never created: size after the put")
        call assert_equal_int(never_created%count, 0_int32, "never created: count after the put")
        call assert_equal_int(hashmap_get(never_created, 'a'), HASHMAP_KEY_NOT_FOUND, "never created: get after the put")

        call create_ok(destroyed, "create")
        call put_ok(destroyed, 'a', 1_int32)
        call hashmap_destroy(destroyed)
        call assert_equal_int(hashmap_get(destroyed, 'a'), HASHMAP_KEY_NOT_FOUND, "destroyed: get")
        call hashmap_put(destroyed, 'a', 1_int32, ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "destroyed: put", 1_int32)
        call assert_equal_int(destroyed%count, 0_int32, "destroyed: count after the put")
    end subroutine test_hashmap_uncreated_and_destroyed

    !> White box: 768 keys in the default 1024 buckets use at least 384 of them, at most two keys
    !| per used bucket on average. A uniform hash fills about 1024(1 - exp(-0.75)) = 540; a hash of
    !| the wrong bytes (a wrong length or address handed to XXH3) fills far fewer, down to 1 for a
    !| hash that ignores the key. No black-box case sees that, since keys are compared in full.
    subroutine test_hashmap_spreads_keys()
        type(hashmap_type) :: map

        call create_ok(map, "create")
        call assert_equal_int(put_numbered(map, 'g', 1_int32, 768_int32), 0_int32, "failed puts")
        call assert_equal_int(map%size, 1024_int32, "precondition: no growth")
        call assert_in_range_int(count_used_buckets(map), 384_int32, 768_int32, "used buckets")
        call hashmap_destroy(map)
    end subroutine test_hashmap_spreads_keys
end module mod_test_hashmap
