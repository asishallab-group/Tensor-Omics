!> The `f42_serde_arrays` suite: the array files of `src/f42/serde/arrays/`, with a child module per
!| published procedure, `mod_test_<procedure>.F90`, which also covers that procedure's
!| `serialize_<type>_<n>d` or `deserialize_<type>_<n>d` wrappers, a child for the header procedures
!| and the published constants, `mod_test_file_header.F90`, and the fixtures they share. This
!| module only gathers the children's cases; `run_tests` sees one suite and never knows the
!| children exist.
!|
!| The ten typed procedures are copies of one another, so each has its own child with the same
!| list of cases. Every case writes its files into a scratch directory of its own and leaves
!| nothing behind; a written file is compared byte for byte with an image the fixtures spell out,
!| and a file to read is written from such an image.
module mod_test_f42_serde_arrays
    use test_suite, only: test_case
    use mod_test_serialize_int_helper, only: get_all_tests_serialize_int_helper
    use mod_test_serialize_real_helper, only: get_all_tests_serialize_real_helper
    use mod_test_serialize_complex_helper, only: get_all_tests_serialize_complex_helper
    use mod_test_serialize_logical_helper, only: get_all_tests_serialize_logical_helper
    use mod_test_serialize_char_helper, only: get_all_tests_serialize_char_helper
    use mod_test_deserialize_int_helper, only: get_all_tests_deserialize_int_helper
    use mod_test_deserialize_real_helper, only: get_all_tests_deserialize_real_helper
    use mod_test_deserialize_complex_helper, only: get_all_tests_deserialize_complex_helper
    use mod_test_deserialize_logical_helper, only: get_all_tests_deserialize_logical_helper
    use mod_test_deserialize_char_helper, only: get_all_tests_deserialize_char_helper
    use mod_test_get_array_metadata, only: get_all_tests_get_array_metadata
    use mod_test_file_header, only: get_all_tests_file_header
    implicit none
    private
    public :: get_all_tests_f42_serde_arrays

contains

    !> Every case of every child.
    function get_all_tests_f42_serde_arrays() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_serialize_int_helper(), &
                     get_all_tests_serialize_real_helper(), &
                     get_all_tests_serialize_complex_helper(), &
                     get_all_tests_serialize_logical_helper(), &
                     get_all_tests_serialize_char_helper(), &
                     get_all_tests_deserialize_int_helper(), &
                     get_all_tests_deserialize_real_helper(), &
                     get_all_tests_deserialize_complex_helper(), &
                     get_all_tests_deserialize_logical_helper(), &
                     get_all_tests_deserialize_char_helper(), &
                     get_all_tests_get_array_metadata(), &
                     get_all_tests_file_header()]
    end function get_all_tests_f42_serde_arrays
end module mod_test_f42_serde_arrays
