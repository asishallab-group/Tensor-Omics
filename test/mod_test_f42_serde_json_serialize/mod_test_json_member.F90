!> The `json_member` cases: strings as keys and as values (escapes, trailing blanks, valid and
!| invalid UTF-8), values of an unsupported type, zeros and subnormals, empty arrays of every
!| type, a key at the root, and a key inside an array.
module mod_test_json_member
    use asserts
    use, intrinsic :: iso_fortran_env, only: int8, int16, int32, int64, real32, real64
    use, intrinsic :: iso_c_binding, only: c_bool
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_OK, ERR_INVALID_UTF8, ERR_INVALID_INPUT
    use f42_serde_json_serialize
    use mod_test_f42_serde_json_serialize_fixtures, only: LF, BS, bytes, n_invalid_utf8_cases, invalid_utf8_case, &
                                                          open_fresh, assert_sequence_failure
    use file_contents, only: remove_file, assert_file_equals, assert_no_file
    implicit none
    private
    public :: get_all_tests_json_member

contains

    !> Every case of `json_member`.
    function get_all_tests_json_member() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(9))
        all_tests(1) = test_case("test_string_escapes", test_string_escapes)
        all_tests(2) = test_case("test_string_trailing_blanks", test_string_trailing_blanks)
        all_tests(3) = test_case("test_utf8_valid_passthrough", test_utf8_valid_passthrough)
        all_tests(4) = test_case("test_utf8_invalid_refused", test_utf8_invalid_refused)
        all_tests(5) = test_case("test_unsupported_types", test_unsupported_types)
        all_tests(6) = test_case("test_zeros_and_subnormals", test_zeros_and_subnormals)
        all_tests(7) = test_case("test_empty_arrays", test_empty_arrays)
        all_tests(8) = test_case("test_key_at_root", test_key_at_root)
        all_tests(9) = test_case("test_key_in_array", test_key_in_array)
    end function get_all_tests_json_member

    !> Every byte below 0x20, the quote and the backslash are escaped; / and DEL are not.
    subroutine test_string_escapes()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=*), parameter :: HEX = "0123456789abcdef"
        type(json_writer) :: w
        integer(int32) :: ierr, code
        character(len=35) :: text
        character(len=:), allocatable :: expected

        call create_scratch_directory(scratch, "string_escapes")
        filename = scratch_file(scratch, "escapes.json")
        do code = 0, 31
            text(code + 1:code + 1) = achar(code)
        end do
        text(33:35) = '"'//BS//"/"
        expected = '"'
        do code = 0, 31
            select case (code)
            case (8)
                expected = expected//BS//"b"
            case (9)
                expected = expected//BS//"t"
            case (10)
                expected = expected//BS//"n"
            case (12)
                expected = expected//BS//"f"
            case (13)
                expected = expected//BS//"r"
            case default
                expected = expected//BS//"u00"//HEX(code/16 + 1:code/16 + 1)//HEX(mod(code, 16) + 1:mod(code, 16) + 1)
            end select
        end do
        expected = expected//BS//'"'//BS//BS//"/"//char(127)//'"'

        call json_open(w, filename, ierr)
        call json_begin_object(w)
        call json_member(w, text//char(127), text//char(127))
        call json_end_object(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "escapes")
        call assert_file_equals(filename, "{"//expected//":"//expected//"}"//LF, "keys and values escaped alike")
        call remove_scratch_directory(scratch)
    end subroutine test_string_escapes

    subroutine test_string_trailing_blanks()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "string_trailing_blanks")
        filename = scratch_file(scratch, "blanks.json")
        call json_open(w, filename, ierr)
        call json_begin_object(w)
        call json_member(w, "key   ", "abc   ")
        call json_member(w, "  lead", "  lead  ")
        call json_member(w, "blank", "     ")
        call json_member(w, "", "")
        call json_member(w, "tab", "a"//achar(9)//"  ")
        call json_end_object(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "blanks")
        call assert_file_equals(filename, '{"key":"abc","  lead":"  lead","blank":"","":"","tab":"a'//BS//'t"}'//LF, &
                                "only trailing blanks are removed")
        call remove_scratch_directory(scratch)
    end subroutine test_string_trailing_blanks

    subroutine test_utf8_valid_passthrough()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr
        ! U+0080, U+00E9, U+07FF, U+0800, U+20AC, U+D7FF, U+E000, U+FFFF, U+10000, U+1F600, U+10FFFF
        integer, parameter :: sequences(*) = [194, 128, 195, 169, 223, 191, 224, 160, 128, &
                                              226, 130, 172, 237, 159, 191, 238, 128, 128, &
                                              239, 191, 191, 240, 144, 128, 128, 240, 159, 152, 128, &
                                              244, 143, 191, 191]
        character(len=:), allocatable :: text

        call create_scratch_directory(scratch, "utf8_valid_passthrough")
        filename = scratch_file(scratch, "utf8_valid.json")
        text = bytes(sequences)

        call json_open(w, filename, ierr)
        call json_begin_object(w)
        call json_member(w, text, text//"x")
        call json_end_object(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "valid UTF-8")
        call assert_file_equals(filename, '{"'//text//'":"'//text//'x"}'//LF, "valid UTF-8 copied unchanged")
        call remove_scratch_directory(scratch)
    end subroutine test_utf8_valid_passthrough

    !> Each malformed sequence on its own, as a value and as a key.
    subroutine test_utf8_invalid_refused()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr, i_case, i_role
        character(len=8) :: bad

        call create_scratch_directory(scratch, "utf8_invalid_refused")
        filename = scratch_file(scratch, "utf8_invalid.json")
        do i_case = 1, n_invalid_utf8_cases()
            bad = invalid_utf8_case(i_case)
            do i_role = 1, 2
                call remove_file(filename)
                call json_open(w, filename, ierr)
                call json_begin_object(w)
                if (i_role == 1) then
                    call json_member(w, "k", "ok"//trim(bad))
                else
                    call json_member(w, "ok"//trim(bad), "v")
                end if
                call json_end_object(w)
                call json_close(w, ierr)
                call assert_err(ierr, ERR_INVALID_UTF8, "invalid UTF-8 case "//i_case//" role "//i_role)
                call assert_equal_int(int(w%failing_call, int32), 3, "member call fails, case "//i_case)
                call assert_no_file(filename, "invalid UTF-8 leaves no file, case "//i_case)
            end do
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_utf8_invalid_refused

    !> Values of a type the writer does not support fail it, as scalars and as arrays, keyed or not.
    subroutine test_unsupported_types()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr, i_case
        real(real32) :: singles(2)
        integer(int16) :: shorts(3)

        call create_scratch_directory(scratch, "unsupported_types")
        filename = scratch_file(scratch, "unsupported.json")
        singles = 1.0_real32
        shorts = 2_int16
        do i_case = 1, 6
            call remove_file(filename)
            call json_open(w, filename, ierr)
            call json_begin_object(w)
            call json_member(w, "ok", 1_int32)
            select case (i_case)
            case (1)
                call json_member(w, "x", 1.0_real32)
            case (2)
                call json_member(w, "x", 1_int8)
            case (3)
                call json_member(w, "x", (1.0_real64, 2.0_real64))
            case (4)
                call json_member(w, "x", singles)
            case (5)
                call json_member(w, "x", shorts)
            case (6)
                call json_begin_array(w, "a")
                call json_element(w, shorts(2:3))
            end select
            call json_close(w, ierr)
            call assert_err(ierr, ERR_INVALID_INPUT, "unsupported type, case "//i_case)
            call assert_equal_int(int(w%failing_call, int32), merge(5, 4, i_case == 6), &
                                  "the call with the unsupported value fails, case "//i_case)
            call assert_no_file(filename, "unsupported type leaves no file, case "//i_case)
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_unsupported_types

    !> A negative zero keeps its sign, and the smallest subnormals, which compare equal to zero
    !| where denormals are flushed, are written in full.
    subroutine test_zeros_and_subnormals()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr
        real(real64) :: smallest_subnormal, subnormal_and_zeros(3)

        call create_scratch_directory(scratch, "zeros_and_subnormals")
        filename = scratch_file(scratch, "zero_bits.json")
        smallest_subnormal = transfer(1_int64, smallest_subnormal)
        subnormal_and_zeros(1) = smallest_subnormal
        subnormal_and_zeros(2) = -0.0_real64
        subnormal_and_zeros(3) = 0.0_real64
        call json_open(w, filename, ierr)
        call json_begin_object(w)
        call json_member(w, "negative_zero", -0.0_real64)
        call json_member(w, "subnormal", smallest_subnormal)
        call json_member(w, "negative_subnormal", -smallest_subnormal)
        call json_member(w, "array", subnormal_and_zeros)
        call json_end_object(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "zeros and subnormals")
        call assert_file_equals(filename, '{"negative_zero":-0.0,"subnormal":4.9406564584124654E-324,' &
                                //'"negative_subnormal":-4.9406564584124654E-324,' &
                                //'"array":[4.9406564584124654E-324,-0.0,0.0]}'//LF, "zeros and subnormals")
        call remove_scratch_directory(scratch)
    end subroutine test_zeros_and_subnormals

    !> An empty array is [] whatever its element type, a type the writer cannot write included,
    !| and whatever holds it: an allocatable, a section, or a named constant. nvfortran 26.9 sends a
    !| zero-size named constant (like a zero-size typed constructor) to `class default`, so the
    !| constants check that the writer does not ask an empty array for its type.
    subroutine test_empty_arrays()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr
        integer(int32) :: values(5)
        ! allocated with no elements, since nvfortran warns about an array declared with zero size
        integer(int32), allocatable :: no_int32(:)
        integer(int64), allocatable :: no_int64(:)
        real(real64), allocatable :: no_real64(:)
        logical(c_bool), allocatable :: no_c_bool(:)
        logical, allocatable :: no_logical(:)
        character(len=5), allocatable :: no_character(:)
        real(real32), allocatable :: no_real32(:)
        integer, allocatable :: no_default_integer(:)
        integer(int32), parameter :: no_int32_constant(0) = [integer(int32) ::]
        integer(int64), parameter :: no_int64_constant(0) = [integer(int64) ::]
        real(real64), parameter :: no_real64_constant(0) = [real(real64) ::]
        logical(c_bool), parameter :: no_c_bool_constant(0) = [logical(c_bool) ::]
        logical, parameter :: no_logical_constant(0) = [logical ::]
        character(len=5), parameter :: no_character_constant(0) = [character(len=5) ::]
        real(real32), parameter :: no_real32_constant(0) = [real(real32) ::]
        integer, parameter :: no_default_integer_constant(0) = [integer ::]

        call create_scratch_directory(scratch, "empty_arrays")
        filename = scratch_file(scratch, "empty_arrays.json")
        allocate (no_int32(0), no_int64(0), no_real64(0), no_c_bool(0), no_logical(0), no_character(0), &
                  no_real32(0), no_default_integer(0))
        values = 1
        call json_open(w, filename, ierr)
        call json_begin_object(w)
        call json_member(w, "int32", no_int32)
        call json_member(w, "int64", no_int64)
        call json_member(w, "real64", no_real64)
        call json_member(w, "c_bool", no_c_bool)
        call json_member(w, "logical", no_logical)
        call json_member(w, "character", no_character)
        call json_member(w, "section", values(4:3))
        call json_member(w, "real32", no_real32)
        call json_begin_array(w, "elements")
        call json_element(w, no_default_integer)
        call json_element(w, values(5:1))
        call json_end_array(w)
        call json_begin_object(w, "named_constants")
        call json_member(w, "int32", no_int32_constant)
        call json_member(w, "int64", no_int64_constant)
        call json_member(w, "real64", no_real64_constant)
        call json_member(w, "c_bool", no_c_bool_constant)
        call json_member(w, "logical", no_logical_constant)
        call json_member(w, "character", no_character_constant)
        call json_member(w, "real32", no_real32_constant)
        call json_member(w, "default_integer", no_default_integer_constant)
        call json_end_object(w)
        call json_end_object(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "empty arrays")
        call assert_file_equals(filename, '{"int32":[],"int64":[],"real64":[],"c_bool":[],"logical":[],' &
                                //'"character":[],"section":[],"real32":[],"elements":[[],[]],' &
                                //'"named_constants":{"int32":[],"int64":[],"real64":[],"c_bool":[],"logical":[],' &
                                //'"character":[],"real32":[],"default_integer":[]}}'//LF, "empty arrays")
        call remove_scratch_directory(scratch)
    end subroutine test_empty_arrays

    subroutine test_key_at_root()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w

        call create_scratch_directory(scratch, "key_at_root")
        filename = scratch_file(scratch, "seq_keyroot.json")
        call open_fresh(w, filename)
        call json_member(w, "k", "v")
        call assert_sequence_failure(w, filename, 2, "member as the root")

        call open_fresh(w, filename)
        call json_begin_array(w, "k")
        call assert_sequence_failure(w, filename, 2, "keyed array as the root")
        call remove_scratch_directory(scratch)
    end subroutine test_key_at_root

    subroutine test_key_in_array()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w

        call create_scratch_directory(scratch, "key_in_array")
        filename = scratch_file(scratch, "seq_keyarray.json")
        call open_fresh(w, filename)
        call json_begin_array(w)
        call json_member(w, "k", 1_int32)
        call assert_sequence_failure(w, filename, 3, "member in an array")

        call open_fresh(w, filename)
        call json_begin_array(w)
        call json_element(w, 1_int32)
        call json_null(w, "k")
        call assert_sequence_failure(w, filename, 4, "keyed null in an array")

        call open_fresh(w, filename)
        call json_begin_array(w)
        call json_begin_object(w, "k")
        call assert_sequence_failure(w, filename, 3, "keyed object in an array")
        call remove_scratch_directory(scratch)
    end subroutine test_key_in_array

end module mod_test_json_member
