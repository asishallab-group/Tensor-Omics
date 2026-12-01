!> The `json_open` cases: opening twice, an existing file, a path that cannot be created, and
!| reusing a closed writer.
!|
!| The cases that span the whole writer live here too, because every call sequence starts with
!| `json_open`: a document of every construct, sticky errors, and random call sequences against a
!| model.
module mod_test_json_open
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_JSON_SEQUENCE, ERR_NAN_INF, ERR_INVALID_UTF8
    use f42_serde_json_serialize
    use mod_test_f42_serde_json_serialize_fixtures, only: LF, BS, open_fresh
    use file_contents, only: read_whole_file, file_exists, remove_file, assert_file_equals, assert_no_file
    implicit none
    private
    public :: get_all_tests_json_open

contains

    !> Every case of `json_open`.
    function get_all_tests_json_open() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(7))
        all_tests(1) = test_case("test_open_twice", test_open_twice)
        all_tests(2) = test_case("test_existing_file_refused", test_existing_file_refused)
        all_tests(3) = test_case("test_unwritable_path", test_unwritable_path)
        all_tests(4) = test_case("test_writer_reuse", test_writer_reuse)
        all_tests(5) = test_case("test_nested_document", test_nested_document)
        all_tests(6) = test_case("test_errors_are_sticky", test_errors_are_sticky)
        all_tests(7) = test_case("test_fuzz_call_sequences", test_fuzz_call_sequences)
    end function get_all_tests_json_open

    !> Opening an open writer fails it and removes the file it was writing.
    subroutine test_open_twice()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: first_file, second_file
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "open_twice")
        first_file = scratch_file(scratch, "open_twice_1.json")
        second_file = scratch_file(scratch, "open_twice_2.json")
        call json_open(w, first_file, ierr)
        call json_begin_array(w)
        call json_open(w, second_file, ierr)
        call assert_err(ierr, ERR_JSON_SEQUENCE, "second open")
        call assert_equal_int(int(w%failing_call, int32), 3, "the second open is the failing call")
        call assert_no_file(first_file, "the first file is deleted")
        call assert_no_file(second_file, "the second file is never created")
        call json_close(w, ierr)
        call assert_err(ierr, ERR_JSON_SEQUENCE, "close returns the first error")
        call remove_scratch_directory(scratch)
    end subroutine test_open_twice

    subroutine test_existing_file_refused()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "existing_file_refused")
        filename = scratch_file(scratch, "existing.json")
        call write_scratch_file(filename, "keep me")

        call clear_stack()
        call json_open(w, filename, ierr)
        call check_error_unit_connected("an existing file is refused")
        call assert_err(ierr, ERR_FILE_OPEN, "an existing file is refused")
        call assert_equal_int(int(w%failing_call, int32), 1, "open is the failing call")
        call json_element(w, 1_int32)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_FILE_OPEN, "close returns the open error")
        call assert_file_equals(filename, "keep me", "the existing file is untouched")
        call remove_scratch_directory(scratch)
    end subroutine test_existing_file_refused

    subroutine test_unwritable_path()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "unwritable_path")
        ! not recorded: neither the directory nor the file may come into being
        filename = scratch%path//"/no_such_directory/out.json"
        call clear_stack()
        call json_open(w, filename, ierr)
        call check_error_unit_connected("a path in a missing directory")
        call assert_err(ierr, ERR_FILE_OPEN, "a path in a missing directory")
        call json_close(w, ierr)
        call assert_err(ierr, ERR_FILE_OPEN, "close returns the open error")
        call assert_no_file(filename, "nothing is created")
        call remove_scratch_directory(scratch)
    end subroutine test_unwritable_path

    !> A closed writer, failed or not, may be opened again and starts from scratch.
    subroutine test_writer_reuse()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "writer_reuse")
        filename = scratch_file(scratch, "reuse.json")
        call open_fresh(w, filename)
        call json_end_array(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_JSON_SEQUENCE, "first use fails")

        call json_open(w, filename, ierr)
        call assert_err(ierr, ERR_OK, "reopen after a failure")
        call assert_equal_int(int(w%failing_call, int32), 0, "the failure is forgotten")
        call json_element(w, 1_int32)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "second use succeeds")
        call assert_file_equals(filename, "1"//LF, "second document")
        call remove_file(filename)

        call json_open(w, filename, ierr)
        call json_element(w, 2_int32)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "third use succeeds")
        call assert_file_equals(filename, "2"//LF, "third document")

        call json_element(w, 3_int32)
        call assert_err(w%ierr, ERR_JSON_SEQUENCE, "a value after close")
        call assert_file_equals(filename, "2"//LF, "a call after close leaves the finished file alone")
        call remove_scratch_directory(scratch)
    end subroutine test_writer_reuse

    !> Every construct once: members of every type, arrays of every type, empty and nested containers.
    subroutine test_nested_document()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr
        logical(c_bool), parameter :: flags(3) = [.true._c_bool, .false._c_bool, .true._c_bool]
        character(len=5), parameter :: words(3) = ["ab   ", "c    ", "     "]
        integer(int32), parameter :: int32_values(3) = [1_int32, -2_int32, 3_int32]
        integer(int64), parameter :: int64_value(1) = [4_int64], int64_pair(2) = [6_int64, 7_int64]
        real(real64), parameter :: real_values(2) = [0.25_real64, 0.0_real64]
        logical, parameter :: default_flags(2) = [.false., .true.]
        integer(int32) :: no_values(0)
        character(len=:), allocatable :: expected

        call create_scratch_directory(scratch, "nested_document")
        filename = scratch_file(scratch, "nested.json")
        call json_open(w, filename, ierr)
        call json_begin_object(w)
        call json_member(w, "i", 1_int32)
        call json_member(w, "l", 2_int64)
        call json_member(w, "r", -2.0_real64)
        call json_member(w, "b", .true._c_bool)
        call json_member(w, "d", .false.)
        call json_member(w, "s", "text")
        call json_null(w, "n")
        call json_member(w, "ia", int32_values)
        call json_member(w, "la", int64_value)
        call json_member(w, "ra", real_values)
        call json_member(w, "ba", flags)
        call json_member(w, "da", default_flags)
        call json_member(w, "sa", words)
        call json_member(w, "empty", no_values)
        call json_begin_object(w, "o")
        call json_end_object(w)
        call json_begin_array(w, "a")
        call json_element(w, 5_int32)
        call json_element(w, int64_pair)
        call json_begin_object(w)
        call json_member(w, "x", "y")
        call json_end_object(w)
        call json_begin_array(w)
        call json_end_array(w)
        call json_null(w)
        call json_element(w, .true._c_bool)
        call json_element(w, 8.0_real64)
        call json_element(w, "z")
        call json_end_array(w)
        call json_end_object(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "nested document")

        expected = '{"i":1,"l":2,"r":-2.0000000000000000E+000,"b":true,"d":false,"s":"text","n":null,' &
                   //'"ia":[1,-2,3],"la":[4],"ra":[2.5000000000000000E-001,0.0],"ba":[true,false,true],' &
                   //'"da":[false,true],"sa":["ab","c",""],"empty":[],"o":{},' &
                   //'"a":[5,[6,7],{"x":"y"},[],null,true,8.0000000000000000E+000,"z"]}'//LF
        call assert_file_equals(filename, expected, "nested document")
        call remove_scratch_directory(scratch)
    end subroutine test_nested_document

    !> The first error stays; later calls, even ones that would fail differently, change nothing.
    subroutine test_errors_are_sticky()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "errors_are_sticky")
        filename = scratch_file(scratch, "seq_sticky.json")
        call open_fresh(w, filename)
        call json_begin_array(w)
        call json_member(w, "k", 1_int32)
        call json_element(w, ieee_value(1.0_real64, ieee_quiet_nan))
        call json_element(w, "ok"//char(255))
        call json_end_object(w)
        call json_end_array(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_JSON_SEQUENCE, "the first error is returned")
        call assert_equal_int(int(w%failing_call, int32), 3, "the first failing call is kept")
        call assert_no_file(filename, "sticky failure leaves no file")
        call remove_scratch_directory(scratch)
    end subroutine test_errors_are_sticky

    !> Seeded random call sequences, about 3% of them with a wrong key choice, some with NaN or
    !| invalid UTF-8. A small model of the rules predicts the text, or the first error and its
    !| call number; the writer must agree on every sequence.
    subroutine test_fuzz_call_sequences()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32), parameter :: n_sequences = 400, max_calls = 40, max_depth = 64
        integer(int32), parameter :: OBJECT = 1, ARRAY = 2
        real(real64), parameter :: real_pair(2) = [0.5_real64, -0.0_real64]
        type(json_writer) :: w
        integer(int64) :: random_state
        integer(int32) :: i_sequence, i_call, n_calls, operation, ierr, i_pick, expected_ierr, expected_call
        integer(int32) :: depth, call_number, n_mismatches
        integer(int32) :: kinds(max_depth)
        logical :: with_key, is_first, root_done, is_value, closes_ok
        character(len=:), allocatable :: expected, piece, got
        logical :: found
        character(len=8) :: key_pool(3), key_text(3)
        character(len=12) :: string_pool(4)
        character(len=16) :: string_text(4)

        call create_scratch_directory(scratch, "fuzz_call_sequences")
        filename = scratch_file(scratch, "fuzz.json")
        ! the backslash is spelled achar(92), which no compiler reads as an escape
        key_pool = [character(len=8) :: "k", 'q"', ""]
        key_text = [character(len=8) :: '"k"', '"q'//BS//'""', '""']
        string_pool = [character(len=12) :: "plain", "tab"//achar(9), "back"//BS//"slash", ""]
        string_text = [character(len=16) :: '"plain"', '"tab'//BS//'t"', '"back'//BS//BS//'slash"', '""']

        random_state = 20260923_int64
        n_mismatches = 0
        do i_sequence = 1, n_sequences
            call remove_file(filename)
            call json_open(w, filename, ierr)
            expected = ""
            expected_ierr = ERR_OK
            expected_call = 0
            depth = 0
            is_first = .true.
            root_done = .false.
            call_number = 1
            n_calls = next_random(random_state, max_calls + 1) - 1
            do i_call = 1, n_calls
                call_number = call_number + 1
                operation = next_random(random_state, 10)
                ! the right key choice, flipped for about 3% of the calls
                with_key = depth > 0
                if (with_key) with_key = kinds(depth) == OBJECT
                if (next_random(random_state, 100) <= 3) with_key = .not. with_key
                i_pick = next_random(random_state, 3)
                if (depth >= max_depth .and. operation <= 2) operation = 5
                is_value = operation /= 3 .and. operation /= 4

                piece = ""
                select case (operation)
                case (1)
                    if (with_key) then
                        call json_begin_object(w, trim(key_pool(i_pick)))
                    else
                        call json_begin_object(w)
                    end if
                    piece = "{"
                case (2)
                    if (with_key) then
                        call json_begin_array(w, trim(key_pool(i_pick)))
                    else
                        call json_begin_array(w)
                    end if
                    piece = "["
                case (3)
                    call json_end_object(w)
                case (4)
                    call json_end_array(w)
                case (5)
                    if (with_key) then
                        call json_member(w, trim(key_pool(i_pick)), -12345_int32)
                    else
                        call json_element(w, -12345_int32)
                    end if
                    piece = "-12345"
                case (6)
                    if (with_key) then
                        call json_member(w, trim(key_pool(i_pick)), string_pool(i_pick + 1))
                    else
                        call json_element(w, string_pool(i_pick + 1))
                    end if
                    piece = trim(string_text(i_pick + 1))
                case (7)
                    if (with_key) then
                        call json_member(w, trim(key_pool(i_pick)), .true._c_bool)
                    else
                        call json_element(w, .true._c_bool)
                    end if
                    piece = "true"
                case (8)
                    if (with_key) then
                        call json_null(w, trim(key_pool(i_pick)))
                    else
                        call json_null(w)
                    end if
                    piece = "null"
                case (9)
                    if (with_key) then
                        call json_member(w, trim(key_pool(i_pick)), real_pair)
                    else
                        call json_element(w, real_pair)
                    end if
                    piece = "[5.0000000000000000E-001,-0.0]"
                case (10)
                    ! rarely a value the writer must refuse for its content
                    if (next_random(random_state, 10) == 1) then
                        if (with_key) then
                            call json_member(w, trim(key_pool(i_pick)), ieee_value(1.0_real64, ieee_quiet_nan))
                        else
                            call json_element(w, ieee_value(1.0_real64, ieee_quiet_nan))
                        end if
                        piece = "NaN"
                    else if (next_random(random_state, 10) == 1) then
                        if (with_key) then
                            call json_member(w, trim(key_pool(i_pick)), "x"//char(192)//char(128))
                        else
                            call json_element(w, "x"//char(192)//char(128))
                        end if
                        piece = "UTF8"
                    else
                        if (with_key) then
                            call json_member(w, trim(key_pool(i_pick)), 7_int64)
                        else
                            call json_element(w, 7_int64)
                        end if
                        piece = "7"
                    end if
                end select

                ! the model
                if (expected_ierr /= ERR_OK) cycle
                if (is_value) then
                    closes_ok = .true.
                    if (depth == 0) then
                        if (root_done .or. with_key) closes_ok = .false.
                    else
                        if ((kinds(depth) == OBJECT) .neqv. with_key) closes_ok = .false.
                    end if
                    if (.not. closes_ok) then
                        expected_ierr = ERR_JSON_SEQUENCE
                    else if (piece == "NaN") then
                        expected_ierr = ERR_NAN_INF
                    else if (piece == "UTF8") then
                        expected_ierr = ERR_INVALID_UTF8
                    end if
                    if (expected_ierr /= ERR_OK) then
                        expected_call = call_number
                        cycle
                    end if
                    if (.not. is_first) expected = expected//","
                    if (with_key) expected = expected//trim(key_text(i_pick))//":"
                    expected = expected//piece
                    is_first = .false.
                    if (operation <= 2) then
                        depth = depth + 1
                        kinds(depth) = merge(OBJECT, ARRAY, operation == 1)
                        is_first = .true.
                    else if (depth == 0) then
                        root_done = .true.
                    end if
                else
                    closes_ok = depth > 0
                    if (closes_ok) closes_ok = kinds(depth) == merge(OBJECT, ARRAY, operation == 3)
                    if (.not. closes_ok) then
                        expected_ierr = ERR_JSON_SEQUENCE
                        expected_call = call_number
                        cycle
                    end if
                    expected = expected//merge("}", "]", operation == 3)
                    depth = depth - 1
                    is_first = .false.
                    if (depth == 0) root_done = .true.
                end if
            end do
            call_number = call_number + 1
            if (expected_ierr == ERR_OK .and. (depth > 0 .or. .not. root_done)) then
                expected_ierr = ERR_JSON_SEQUENCE
                expected_call = call_number
            end if

            call json_close(w, ierr)
            if (ierr /= expected_ierr .or. w%failing_call /= expected_call) then
                n_mismatches = n_mismatches + 1
                call assert_equal_int(ierr, expected_ierr, "fuzz sequence "//i_sequence//": error")
                call assert_equal_int(int(w%failing_call, int32), expected_call, "fuzz sequence "//i_sequence//": call")
            end if
            if (expected_ierr == ERR_OK) then
                call read_whole_file(filename, got, found)
                if (.not. found .or. got /= expected//LF .or. len(got) /= len(expected) + 1) then
                    n_mismatches = n_mismatches + 1
                    call assert_file_equals(filename, expected//LF, "fuzz sequence "//i_sequence//": text")
                end if
            else
                if (file_exists(filename)) n_mismatches = n_mismatches + 1
                call assert_no_file(filename, "fuzz sequence "//i_sequence//": no file")
            end if
            if (n_mismatches > 5) exit
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_fuzz_call_sequences

    !> A random integer from 1 to `n_choices`, by the Park-Miller generator (no overflow in int64).
    function next_random(state, n_choices) result(choice)
        integer(int64), intent(inout) :: state
        integer(int32), intent(in) :: n_choices
        integer(int32) :: choice

        state = mod(state*48271_int64, 2147483647_int64)
        choice = int(mod(state, int(n_choices, int64)), int32) + 1
    end function next_random

end module mod_test_json_open
