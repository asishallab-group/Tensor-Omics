!> The `json_is_valid_utf8` cases: valid and invalid strings.
module mod_test_json_is_valid_utf8
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite, only: test_case
    use f42_serde_json_serialize
    use mod_test_f42_serde_json_serialize_fixtures, only: bytes, n_invalid_utf8_cases, invalid_utf8_case
    implicit none
    private
    public :: get_all_tests_json_is_valid_utf8

contains

    !> Every case of `json_is_valid_utf8`.
    function get_all_tests_json_is_valid_utf8() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(1))
        all_tests(1) = test_case("test_utf8_validator", test_utf8_validator)
    end function get_all_tests_json_is_valid_utf8

    subroutine test_utf8_validator()
        integer, parameter :: emoji(4) = [240, 159, 152, 128], largest_code_point(4) = [244, 143, 191, 191]
        integer(int32) :: i_case

        call assert_true(json_is_valid_utf8(""), "empty is valid")
        call assert_true(json_is_valid_utf8("plain ascii "//achar(0)//char(127)), "ASCII is valid")
        call assert_true(json_is_valid_utf8(bytes(emoji)//"   "), "emoji then blanks")
        call assert_true(json_is_valid_utf8(bytes(largest_code_point)), "U+10FFFF")
        do i_case = 1, n_invalid_utf8_cases()
            call assert_false(json_is_valid_utf8("a"//invalid_utf8_case(i_case)), "invalid case "//i_case)
        end do
    end subroutine test_utf8_validator

end module mod_test_json_is_valid_utf8
