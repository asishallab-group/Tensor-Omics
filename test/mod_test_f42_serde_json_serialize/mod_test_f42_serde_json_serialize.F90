!> The `f42_serde_json_serialize` suite: one suite for the module, with a child module per
!| published procedure that has cases of its own, `mod_test_<procedure>.F90`, and the fixtures
!| they share. The whole suite lives in `test/mod_test_f42_serde_json_serialize/`. This module
!| only gathers the children's cases; `run_tests` sees one suite and never knows the children
!| exist.
!|
!| A case belongs to the procedure it checks, and a case of an error to the procedure that
!| reports it, except a value in the wrong place inside a container (a key in an array, none in
!| an object), which lives with the `json_begin_object` or `json_begin_array` that opened the
!| container. The cases that span the whole writer (a document of every construct, sticky
!| errors, random call sequences) live in the `json_open` child, where every sequence starts.
!| `json_null` has no child, because no case is its own: the cases that call it check rules
!| every value shares (any value may be the root, a value in the wrong place) or span the whole
!| writer.
!|
!| Every case writes its files into a scratch directory of its own and leaves nothing behind.
!| A file is compared byte for byte only where every compiler must produce the same bytes
!| (integers, strings, and reals whose 17-digit form is exact); other reals are read back and
!| compared bit for bit, because compilers may round the 17th digit differently.
module mod_test_f42_serde_json_serialize
    use test_suite, only: test_case
    use mod_test_json_open, only: get_all_tests_json_open
    use mod_test_json_close, only: get_all_tests_json_close
    use mod_test_json_begin_object, only: get_all_tests_json_begin_object
    use mod_test_json_begin_array, only: get_all_tests_json_begin_array
    use mod_test_json_end_object, only: get_all_tests_json_end_object
    use mod_test_json_end_array, only: get_all_tests_json_end_array
    use mod_test_json_member, only: get_all_tests_json_member
    use mod_test_json_element, only: get_all_tests_json_element
    use mod_test_json_is_valid_utf8, only: get_all_tests_json_is_valid_utf8
    implicit none
    private
    public :: get_all_tests_f42_serde_json_serialize

contains

    !> Every case of every child, in the order of the module's declarations.
    function get_all_tests_f42_serde_json_serialize() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_json_open(), &
                     get_all_tests_json_close(), &
                     get_all_tests_json_begin_object(), &
                     get_all_tests_json_begin_array(), &
                     get_all_tests_json_end_object(), &
                     get_all_tests_json_end_array(), &
                     get_all_tests_json_member(), &
                     get_all_tests_json_element(), &
                     get_all_tests_json_is_valid_utf8()]
    end function get_all_tests_f42_serde_json_serialize
end module mod_test_f42_serde_json_serialize
