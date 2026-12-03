!> The `json_element` cases: scalar roots, integers and reals (extremes, exact text, round trips,
!| arrays across formatting blocks), NaN and infinity, both logical kinds, array sections, a
!| second root, a writer that is not open, a string longer than the buffer, output larger than
!| the buffer, and a value without a key inside an object.
module mod_test_json_element
    use asserts
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_OK, ERR_JSON_SEQUENCE, ERR_NAN_INF
    use f42_serde_json_serialize
    use mod_test_f42_serde_json_serialize_fixtures, only: LF, open_fresh, assert_sequence_failure, &
                                                          read_real_array_file, count_bit_mismatches
    use file_contents, only: remove_file, assert_file_equals, assert_no_file
    implicit none
    private
    public :: get_all_tests_json_element

contains

    !> Every case of `json_element`.
    function get_all_tests_json_element() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(15))
        all_tests(1) = test_case("test_scalar_roots", test_scalar_roots)
        all_tests(2) = test_case("test_integer_extremes", test_integer_extremes)
        all_tests(3) = test_case("test_integer_arrays_across_blocks", test_integer_arrays_across_blocks)
        all_tests(4) = test_case("test_real_exact_text", test_real_exact_text)
        all_tests(5) = test_case("test_real_round_trip", test_real_round_trip)
        all_tests(6) = test_case("test_real_array_across_blocks", test_real_array_across_blocks)
        all_tests(7) = test_case("test_nan_refused", test_nan_refused)
        all_tests(8) = test_case("test_infinity_refused_in_array", test_infinity_refused_in_array)
        all_tests(9) = test_case("test_boolean_kinds", test_boolean_kinds)
        all_tests(10) = test_case("test_array_sections", test_array_sections)
        all_tests(11) = test_case("test_second_root", test_second_root)
        all_tests(12) = test_case("test_writer_not_open", test_writer_not_open)
        all_tests(13) = test_case("test_string_longer_than_buffer", test_string_longer_than_buffer)
        all_tests(14) = test_case("test_output_larger_than_buffer", test_output_larger_than_buffer)
        all_tests(15) = test_case("test_value_without_key_in_object", test_value_without_key_in_object)
    end function get_all_tests_json_element

    !> Any value may be the root.
    subroutine test_scalar_roots()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr, i_case

        call create_scratch_directory(scratch, "scalar_roots")
        filename = scratch_file(scratch, "scalar_root.json")
        do i_case = 1, 6
            call remove_file(filename)
            call json_open(w, filename, ierr)
            select case (i_case)
            case (1)
                call json_element(w, 42_int32)
            case (2)
                call json_element(w, -7_int64)
            case (3)
                call json_element(w, 0.5_real64)
            case (4)
                call json_element(w, "root")
            case (5)
                call json_element(w, .false.)
            case (6)
                call json_null(w)
            end select
            call json_close(w, ierr)
            call assert_err(ierr, ERR_OK, "scalar root "//i_case)
            select case (i_case)
            case (1)
                call assert_file_equals(filename, "42"//LF, "int32 root")
            case (2)
                call assert_file_equals(filename, "-7"//LF, "int64 root")
            case (3)
                call assert_file_equals(filename, "5.0000000000000000E-001"//LF, "real root")
            case (4)
                call assert_file_equals(filename, '"root"'//LF, "string root")
            case (5)
                call assert_file_equals(filename, "false"//LF, "logical root")
            case (6)
                call assert_file_equals(filename, "null"//LF, "null root")
            end select
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_scalar_roots

    subroutine test_integer_extremes()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr, lowest_int32, pair32(2)
        integer(int64) :: lowest_int64, pair64(2)

        call create_scratch_directory(scratch, "integer_extremes")
        filename = scratch_file(scratch, "integers.json")
        ! the most negative values, computed because no literal can spell them
        lowest_int32 = -huge(1_int32)
        lowest_int32 = lowest_int32 - 1_int32
        lowest_int64 = -huge(1_int64)
        lowest_int64 = lowest_int64 - 1_int64
        call json_open(w, filename, ierr)
        call json_begin_array(w)
        call json_element(w, 0_int32)
        call json_element(w, -1_int32)
        call json_element(w, huge(1_int32))
        call json_element(w, lowest_int32)
        call json_element(w, huge(1_int64))
        call json_element(w, lowest_int64)
        pair32(1) = huge(1_int32)
        pair32(2) = lowest_int32
        pair64(1) = huge(1_int64)
        pair64(2) = lowest_int64
        call json_element(w, pair32)
        call json_element(w, pair64)
        call json_end_array(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "integer extremes")
        call assert_file_equals(filename, "[0,-1,2147483647,-2147483648,9223372036854775807,-9223372036854775808," &
                                //"[2147483647,-2147483648],[9223372036854775807,-9223372036854775808]]"//LF, &
                                "integer extremes")
        call remove_scratch_directory(scratch)
    end subroutine test_integer_extremes

    !> Arrays longer than one formatting block keep every element and one comma between neighbours.
    subroutine test_integer_arrays_across_blocks()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32), parameter :: n_values = 600
        type(json_writer) :: w
        integer(int32) :: ierr, i_value
        integer(int32) :: values32(n_values)
        integer(int64) :: values64(n_values)
        character(len=:), allocatable :: expected32, expected64
        character(len=24) :: digits

        call create_scratch_directory(scratch, "integer_arrays_across_blocks")
        filename = scratch_file(scratch, "integer_blocks.json")
        do i_value = 1, n_values
            values32(i_value) = i_value*(-1)**i_value
            values64(i_value) = int(i_value, int64)*10000000000_int64
        end do
        expected32 = "["
        expected64 = "["
        do i_value = 1, n_values
            if (i_value > 1) then
                expected32 = expected32//","
                expected64 = expected64//","
            end if
            write (digits, "(I0)") values32(i_value)
            expected32 = expected32//trim(digits)
            write (digits, "(I0)") values64(i_value)
            expected64 = expected64//trim(digits)
        end do

        call json_open(w, filename, ierr)
        call json_begin_array(w)
        call json_element(w, values32)
        call json_element(w, values64)
        call json_end_array(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "integer arrays")
        call assert_file_equals(filename, "["//expected32//"],"//expected64//"]]"//LF, "integer arrays across blocks")
        call remove_scratch_directory(scratch)
    end subroutine test_integer_arrays_across_blocks

    !> Reals whose 17 significant digits are exact print identically everywhere; zeros come from the bits.
    subroutine test_real_exact_text()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        real(real64), parameter :: zeros_and_three(3) = [0.0_real64, -0.0_real64, 3.0_real64]
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "real_exact_text")
        filename = scratch_file(scratch, "real_text.json")
        call json_open(w, filename, ierr)
        call json_begin_array(w)
        call json_element(w, 0.0_real64)
        call json_element(w, -0.0_real64)
        call json_element(w, 1.0_real64)
        call json_element(w, -2.0_real64)
        call json_element(w, 0.5_real64)
        call json_element(w, 1024.0_real64)
        call json_element(w, -0.125_real64)
        call json_element(w, 2.0_real64**(-20))
        call json_element(w, zeros_and_three)
        call json_end_array(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "exact reals")
        call assert_file_equals(filename, "[0.0,-0.0,1.0000000000000000E+000,-2.0000000000000000E+000," &
                                //"5.0000000000000000E-001,1.0240000000000000E+003,-1.2500000000000000E-001," &
                                //"9.5367431640625000E-007,[0.0,-0.0,3.0000000000000000E+000]]"//LF, "exact reals")
        call remove_scratch_directory(scratch)
    end subroutine test_real_exact_text

    !> 17 digits read back as the same double, including the extremes and subnormals.
    subroutine test_real_round_trip()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32), parameter :: n_values = 14
        type(json_writer) :: w
        integer(int32) :: ierr, i_value
        real(real64) :: values(n_values), parsed(n_values)

        call create_scratch_directory(scratch, "real_round_trip")
        filename = scratch_file(scratch, "real_round_trip.json")
        values = [0.1_real64, 1.0_real64/3.0_real64, acos(-1.0_real64), huge(1.0_real64), -huge(1.0_real64), &
                  tiny(1.0_real64), -tiny(1.0_real64), transfer(1_int64, 1.0_real64), &
                  transfer(int(z'000FFFFFFFFFFFFF', int64), 1.0_real64), 1.0e300_real64, -1.0e-300_real64, &
                  -0.0_real64, 123456789.123456789_real64, nearest(1.0_real64, 2.0_real64)]

        call json_open(w, filename, ierr)
        call json_element(w, values)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "round trip written")
        call read_real_array_file(filename, parsed, ierr)
        call assert_equal_int(ierr, 0, "round trip file parses")
        do i_value = 1, n_values
            call assert_true(transfer(parsed(i_value), 0_int64) == transfer(values(i_value), 0_int64), &
                             "value "//i_value//" reads back bit for bit")
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_real_round_trip

    !> An array spanning three formatting blocks, zeros at the block edges included.
    subroutine test_real_array_across_blocks()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32), parameter :: n_values = 600
        type(json_writer) :: w
        integer(int32) :: ierr, i_value
        real(real64) :: values(n_values), parsed(n_values)

        call create_scratch_directory(scratch, "real_array_across_blocks")
        filename = scratch_file(scratch, "real_blocks.json")
        do i_value = 1, n_values
            values(i_value) = sqrt(real(i_value, real64))*(-1.0_real64)**i_value
        end do
        values([1, 256, 257, 512, 513, 600]) = [0.0_real64, -0.0_real64, 0.0_real64, 0.0_real64, -0.0_real64, 0.0_real64]

        call json_open(w, filename, ierr)
        call json_element(w, values)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "real blocks written")
        call read_real_array_file(filename, parsed, ierr)
        call assert_equal_int(ierr, 0, "real blocks parse")
        call assert_equal_int(count_bit_mismatches(parsed, values), 0, "every value of three blocks reads back bit for bit")
        call remove_scratch_directory(scratch)
    end subroutine test_real_array_across_blocks

    !> A scalar NaN, +Inf or -Inf, as a member and as an element.
    subroutine test_nan_refused()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr, i_case, i_role
        real(real64) :: non_finite(3)

        call create_scratch_directory(scratch, "nan_refused")
        filename = scratch_file(scratch, "nan.json")
        ! one by one: a constructor of function results is built in a temporary first
        non_finite(1) = ieee_value(1.0_real64, ieee_quiet_nan)
        non_finite(2) = ieee_value(1.0_real64, ieee_positive_inf)
        non_finite(3) = ieee_value(1.0_real64, ieee_negative_inf)
        do i_case = 1, 3
            do i_role = 1, 2
                call remove_file(filename)
                call json_open(w, filename, ierr)
                if (i_role == 1) then
                    call json_begin_object(w)
                    call json_member(w, "x", non_finite(i_case))
                else
                    call json_begin_array(w)
                    call json_element(w, non_finite(i_case))
                end if
                call assert_err(w%ierr, ERR_NAN_INF, "non-finite scalar, case "//i_case//" role "//i_role)
                call assert_equal_int(int(w%failing_call, int32), 3, "it fails the third call, case "//i_case)
                call assert_no_file(filename, "it deletes the file at once, case "//i_case)
                call json_close(w, ierr)
                call assert_err(ierr, ERR_NAN_INF, "close returns the error, case "//i_case)
                call assert_no_file(filename, "it leaves no file, case "//i_case)
            end do
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_nan_refused

    !> Every kind of non-finite value, at a block edge or inside a block: the infinities, a quiet,
    !| a signalling and a negative NaN, each built where needed from its bits.
    subroutine test_infinity_refused_in_array()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr, i_case
        real(real64) :: values(300)

        call create_scratch_directory(scratch, "infinity_refused_in_array")
        filename = scratch_file(scratch, "infinity.json")
        do i_case = 1, 5
            values = 1.0_real64
            select case (i_case)
            case (1)
                values(300) = ieee_value(1.0_real64, ieee_positive_inf)
            case (2)
                values(1) = ieee_value(1.0_real64, ieee_negative_inf)
            case (3)
                values(257) = ieee_value(1.0_real64, ieee_quiet_nan)
            case (4)
                values(256) = transfer(int(z'7FF0000000000001', int64), 1.0_real64)
            case (5)
                values(2) = transfer(int(z'FFF8000000000000', int64), 1.0_real64)
            end select
            call remove_file(filename)
            call json_open(w, filename, ierr)
            call json_begin_array(w)
            call json_element(w, values)
            call json_close(w, ierr)
            call assert_err(ierr, ERR_NAN_INF, "non-finite array element, case "//i_case)
            call assert_equal_int(int(w%failing_call, int32), 3, "the array call fails, case "//i_case)
            call assert_no_file(filename, "non-finite element leaves no file, case "//i_case)
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_infinity_refused_in_array

    !> c_bool with the byte value C writes for true (1), and default logical arrays.
    subroutine test_boolean_kinds()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr
        logical, parameter :: default_pair(2) = [.true., .false.]
        logical(c_bool) :: c_true(2)

        call create_scratch_directory(scratch, "boolean_kinds")
        filename = scratch_file(scratch, "booleans.json")
        c_true(1) = transfer(1_int8, c_true(1))
        c_true(2) = transfer(0_int8, c_true(2))
        call json_open(w, filename, ierr)
        call json_begin_array(w)
        call json_element(w, c_true(1))
        call json_element(w, c_true)
        call json_element(w, default_pair)
        call json_end_array(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "booleans")
        call assert_file_equals(filename, "[true,[true,false],[true,false]]"//LF, "booleans of both kinds")
        call remove_scratch_directory(scratch)
    end subroutine test_boolean_kinds

    !> Sections that are not one contiguous run: stride 2, a negative stride, a non-unit lower
    !| bound, a matrix row and a matrix column, for integers, reals, booleans and strings. The
    !| expected text is built by walking the indices explicitly.
    subroutine test_array_sections()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr, i, j
        integer(int32) :: numbers(-7:2), number_matrix(3, 4)
        real(real64) :: reals(-7:2), real_matrix(3, 4)
        logical(c_bool) :: flags(-7:2), flag_matrix(3, 4)
        character(len=2) :: letters(-7:2), letter_matrix(3, 4)
        character(len=:), allocatable :: expected

        call create_scratch_directory(scratch, "array_sections")
        filename = scratch_file(scratch, "sections.json")
        do i = -7, 2
            numbers(i) = 10*i
            reals(i) = real(i, real64)
            flags(i) = mod(i + 9, 3) == 1
            letters(i) = achar(iachar("a") + i + 7)
        end do
        do j = 1, 4
            do i = 1, 3
                number_matrix(i, j) = 10*i + j
                real_matrix(i, j) = real(i + 3*(j - 1) - 6, real64)
                flag_matrix(i, j) = mod(i + j, 2) == 0
                letter_matrix(i, j) = achar(iachar("A") + i - 1)//achar(iachar("0") + j)
            end do
        end do

        call json_open(w, filename, ierr)
        call json_begin_array(w)
        call json_element(w, numbers(-7:2:2))
        call json_element(w, numbers(2:-7:-3))
        call json_element(w, numbers(-5:-3))
        call json_element(w, numbers)
        call json_element(w, number_matrix(2, :))
        call json_element(w, number_matrix(:, 3))
        call json_element(w, reals(-7:2:2))
        call json_element(w, reals(2:-7:-3))
        call json_element(w, real_matrix(2, :))
        call json_element(w, real_matrix(:, 3))
        call json_element(w, flags(-7:2:2))
        call json_element(w, flags(2:-7:-3))
        call json_element(w, flag_matrix(2, :))
        call json_element(w, flag_matrix(:, 3))
        call json_element(w, letters(-7:2:2))
        call json_element(w, letters(2:-7:-3))
        call json_element(w, letter_matrix(2, :))
        call json_element(w, letter_matrix(:, 3))
        call json_end_array(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "sections")

        expected = "["//int_list(numbers, -7, -7, 2, 2)//","//int_list(numbers, -7, 2, -7, -3)//"," &
                   //int_list(numbers, -7, -5, -3, 1)//","//int_list(numbers, -7, -7, 2, 1)//"," &
                   //int_list(number_matrix(2, :), 1, 1, 4, 1)//","//int_list(number_matrix(:, 3), 1, 1, 3, 1)
        expected = expected//","//real_list(reals, -7, -7, 2, 2)//","//real_list(reals, -7, 2, -7, -3)//"," &
                   //real_list(real_matrix(2, :), 1, 1, 4, 1)//","//real_list(real_matrix(:, 3), 1, 1, 3, 1)
        expected = expected//","//flag_list(flags, -7, -7, 2, 2)//","//flag_list(flags, -7, 2, -7, -3)//"," &
                   //flag_list(flag_matrix(2, :), 1, 1, 4, 1)//","//flag_list(flag_matrix(:, 3), 1, 1, 3, 1)
        expected = expected//","//letter_list(letters, -7, -7, 2, 2)//","//letter_list(letters, -7, 2, -7, -3)//"," &
                   //letter_list(letter_matrix(2, :), 1, 1, 4, 1)//","//letter_list(letter_matrix(:, 3), 1, 1, 3, 1)//"]"//LF
        call assert_file_equals(filename, expected, "sections")
        ! a spot check of the builders themselves, so the comparison cannot pass by agreement alone
        call assert_string_equal(int_list(numbers, -7, 2, -7, -3), "[20,-10,-40,-70]", "negative stride, by hand")
        call assert_string_equal(letter_list(letter_matrix(2, :), 1, 1, 4, 1), '["B1","B2","B3","B4"]', "row, by hand")
        call remove_scratch_directory(scratch)
    end subroutine test_array_sections

    !> `[values(first), values(first+step), ...]` for integers, walking the indices one by one;
    !| `lower` is the index the first element of `values` has in the caller.
    function int_list(values, lower, first, last, step) result(text)
        integer(int32), intent(in) :: values(:)
        integer, intent(in) :: lower, first, last, step
        character(len=:), allocatable :: text
        character(len=16) :: digits
        integer :: i

        text = "["
        do i = first, last, step
            write (digits, "(I0)") values(i - lower + 1)
            if (i /= first) text = text//","
            text = text//trim(digits)
        end do
        text = text//"]"
    end function int_list

    !> The same for reals holding small whole numbers, whose 17-digit text is written out here.
    function real_list(values, lower, first, last, step) result(text)
        real(real64), intent(in) :: values(:)
        integer, intent(in) :: lower, first, last, step
        character(len=:), allocatable :: text
        integer :: i, whole

        text = "["
        do i = first, last, step
            whole = nint(values(i - lower + 1))
            if (i /= first) text = text//","
            if (whole == 0) then
                text = text//"0.0"
            else
                ! a digit by substring: nvfortran 26.9 pads achar() of a variable in a concatenation
                if (whole < 0) text = text//"-"
                text = text//"0123456789"(abs(whole) + 1:abs(whole) + 1)//".0000000000000000E+000"
            end if
        end do
        text = text//"]"
    end function real_list

    function flag_list(values, lower, first, last, step) result(text)
        logical(c_bool), intent(in) :: values(:)
        integer, intent(in) :: lower, first, last, step
        character(len=:), allocatable :: text
        integer :: i

        text = "["
        do i = first, last, step
            if (i /= first) text = text//","
            if (values(i - lower + 1)) then
                text = text//"true"
            else
                text = text//"false"
            end if
        end do
        text = text//"]"
    end function flag_list

    function letter_list(values, lower, first, last, step) result(text)
        character(len=*), intent(in) :: values(:)
        integer, intent(in) :: lower, first, last, step
        character(len=:), allocatable :: text
        integer :: i

        text = "["
        do i = first, last, step
            if (i /= first) text = text//","
            text = text//'"'//trim(values(i - lower + 1))//'"'
        end do
        text = text//"]"
    end function letter_list

    subroutine test_second_root()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w

        call create_scratch_directory(scratch, "second_root")
        filename = scratch_file(scratch, "seq_tworoots.json")
        call open_fresh(w, filename)
        call json_element(w, 1_int32)
        call json_element(w, 2_int32)
        call assert_sequence_failure(w, filename, 3, "second scalar root")

        call open_fresh(w, filename)
        call json_begin_array(w)
        call json_end_array(w)
        call json_begin_object(w)
        call assert_sequence_failure(w, filename, 4, "second container root")
        call remove_scratch_directory(scratch)
    end subroutine test_second_root

    subroutine test_writer_not_open()
        type(json_writer) :: unopened_for_value, unopened_for_close
        integer(int32) :: ierr

        call json_element(unopened_for_value, 1_int32)
        call assert_err(unopened_for_value%ierr, ERR_JSON_SEQUENCE, "value on a writer never opened")

        call json_close(unopened_for_close, ierr)
        call assert_err(ierr, ERR_JSON_SEQUENCE, "close on a writer never opened")
    end subroutine test_writer_not_open

    !> A string larger than the whole buffer bypasses it.
    subroutine test_string_longer_than_buffer()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32), parameter :: text_length = 300000
        type(json_writer) :: w
        integer(int32) :: ierr
        character(len=:), allocatable :: text

        call create_scratch_directory(scratch, "string_longer_than_buffer")
        filename = scratch_file(scratch, "long_string.json")
        allocate (character(len=text_length) :: text)
        text(:) = repeat("abcdefghij", text_length/10)
        call json_open(w, filename, ierr)
        call json_begin_array(w)
        call json_element(w, "head")
        call json_element(w, text)
        call json_element(w, "tail")
        call json_end_array(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "long string")
        call assert_file_equals(filename, '["head","'//text//'","tail"]'//LF, "long string")
        call remove_scratch_directory(scratch)
    end subroutine test_string_longer_than_buffer

    !> A document of several buffers' worth is written in full.
    subroutine test_output_larger_than_buffer()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32), parameter :: n_values = 40000
        type(json_writer) :: w
        integer(int32) :: ierr, i_value
        real(real64), allocatable :: values(:), parsed(:)

        call create_scratch_directory(scratch, "output_larger_than_buffer")
        filename = scratch_file(scratch, "large.json")
        allocate (values(n_values), parsed(n_values))
        do i_value = 1, n_values
            values(i_value) = real(i_value, real64)/7.0_real64
        end do
        call json_open(w, filename, ierr)
        call json_element(w, values)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "large document")
        call read_real_array_file(filename, parsed, ierr)
        call assert_equal_int(ierr, 0, "large document parses")
        call assert_equal_int(count_bit_mismatches(parsed, values), 0, "large document reads back bit for bit")
        call remove_scratch_directory(scratch)
    end subroutine test_output_larger_than_buffer

    subroutine test_value_without_key_in_object()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w

        call create_scratch_directory(scratch, "value_without_key_in_object")
        filename = scratch_file(scratch, "seq_nokey.json")
        call open_fresh(w, filename)
        call json_begin_object(w)
        call json_element(w, 1_int32)
        call assert_sequence_failure(w, filename, 3, "value without key in an object")

        call open_fresh(w, filename)
        call json_begin_object(w)
        call json_begin_array(w)
        call assert_sequence_failure(w, filename, 3, "array without key in an object")

        call open_fresh(w, filename)
        call json_begin_object(w)
        call json_null(w)
        call assert_sequence_failure(w, filename, 3, "null without key in an object")
        call remove_scratch_directory(scratch)
    end subroutine test_value_without_key_in_object

end module mod_test_json_element
