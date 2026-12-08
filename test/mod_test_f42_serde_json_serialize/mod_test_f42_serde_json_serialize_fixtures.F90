!> What the children of the `f42_serde_json_serialize` suite share: the line feed and the
!| backslash, the malformed UTF-8 sequences, the helpers of the sequence-violation cases, and
!| reading a file of reals back.
module mod_test_f42_serde_json_serialize_fixtures
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use tox_errors, only: ERR_OK, ERR_JSON_SEQUENCE
    use f42_serde_json_serialize
    use file_contents, only: read_whole_file, remove_file, assert_no_file
    implicit none
    private
    public :: LF, BS
    public :: bytes, n_invalid_utf8_cases, invalid_utf8_case, open_fresh, assert_sequence_failure, &
              read_real_array_file, count_bit_mismatches

    character(len=*), parameter :: LF = achar(10)
    character(len=*), parameter :: BS = achar(92)

contains

    !> The string made of the given byte values.
    function bytes(values) result(text)
        integer, intent(in) :: values(:)
        character(len=size(values)) :: text
        integer :: i_byte

        do i_byte = 1, size(values)
            text(i_byte:i_byte) = achar(values(i_byte))
        end do
    end function bytes

    integer(int32) function n_invalid_utf8_cases()
        n_invalid_utf8_cases = 21
    end function n_invalid_utf8_cases

    !> One malformed UTF-8 sequence per case: stray continuations, overlongs, surrogates, beyond
    !| U+10FFFF, truncations, and a continuation that is not one.
    function invalid_utf8_case(i_case) result(text)
        integer(int32), intent(in) :: i_case
        character(len=8) :: text
        integer, allocatable :: sequence(:)

        allocate (sequence(0))
        select case (i_case)
        case (1); sequence = [128]                    ! lone continuation
        case (2); sequence = [191]                    ! lone continuation
        case (3); sequence = [192, 128]               ! overlong NUL
        case (4); sequence = [193, 191]               ! overlong U+007F
        case (5); sequence = [224, 128, 128]          ! overlong 3-byte
        case (6); sequence = [224, 159, 191]          ! overlong U+07FF
        case (7); sequence = [240, 128, 128, 128]     ! overlong 4-byte
        case (8); sequence = [240, 143, 191, 191]     ! overlong U+FFFF
        case (9); sequence = [237, 160, 128]          ! surrogate U+D800
        case (10); sequence = [237, 191, 191]         ! surrogate U+DFFF
        case (11); sequence = [244, 144, 128, 128]    ! U+110000
        case (12); sequence = [245, 128, 128, 128]    ! lead byte beyond U+10FFFF
        case (13); sequence = [255]                   ! never valid
        case (14); sequence = [195]                   ! truncated 2-byte
        case (15); sequence = [226, 130]              ! truncated 3-byte
        case (16); sequence = [240, 159, 152]         ! truncated 4-byte
        case (17); sequence = [195, 65]               ! continuation that is ASCII
        case (18); sequence = [226, 130, 32, 172]     ! blank inside a sequence
        case (19); sequence = [226, 130, 65]          ! ASCII as the third byte of three
        case (20); sequence = [240, 159, 152, 65]     ! ASCII as the fourth byte of four
        case (21); sequence = [240, 159, 65, 128]     ! ASCII as the third byte of four
        end select
        text = bytes(sequence)
    end function invalid_utf8_case

    !> Remove a leftover file and open the writer on it.
    subroutine open_fresh(w, filename)
        type(json_writer), intent(inout) :: w
        character(len=*), intent(in) :: filename
        integer(int32) :: ierr

        call remove_file(filename)
        call json_open(w, filename, ierr)
        call assert_err(ierr, ERR_OK, "open "//filename)
    end subroutine open_fresh

    !> After a sequence violation: the error, the call that caused it, no file, and close agrees.
    subroutine assert_sequence_failure(w, filename, failing_call, msg)
        type(json_writer), intent(inout) :: w
        character(len=*), intent(in) :: filename
        integer(int32), intent(in) :: failing_call
        character(len=*), intent(in) :: msg
        integer(int32) :: ierr

        call assert_err(w%ierr, ERR_JSON_SEQUENCE, msg)
        call assert_equal_int(int(w%failing_call, int32), failing_call, msg//": failing call")
        call assert_no_file(filename, msg//": file deleted at once")
        call json_close(w, ierr)
        call assert_err(ierr, ERR_JSON_SEQUENCE, msg//": close returns it")
        call assert_equal_int(int(w%failing_call, int32), failing_call, msg//": close keeps the call")
        call assert_no_file(filename, msg//": no file after close")
    end subroutine assert_sequence_failure

    !> Read a file holding one JSON array of numbers back into reals.
    subroutine read_real_array_file(filename, values, ierr)
        character(len=*), intent(in) :: filename
        real(real64), intent(out) :: values(:)
        integer(int32), intent(out) :: ierr
        character(len=:), allocatable :: content
        logical :: found
        integer :: array_end

        values = 0.0_real64
        call read_whole_file(filename, content, found)
        ierr = 1
        if (.not. found) return
        array_end = index(content, "]", back=.true.)
        if (content(1:1) /= "[" .or. array_end < 2) return
        ! list-directed input takes the commas as separators
        read (content(2:array_end - 1), *, iostat=ierr) values
    end subroutine read_real_array_file

    !> How many of two equally long arrays differ in their bits.
    integer(int32) function count_bit_mismatches(actual, expected)
        real(real64), intent(in) :: actual(:), expected(:)
        integer :: i_value

        count_bit_mismatches = 0
        do i_value = 1, size(expected)
            if (transfer(actual(i_value), 0_int64) /= transfer(expected(i_value), 0_int64)) &
                count_bit_mismatches = count_bit_mismatches + 1
        end do
    end function count_bit_mismatches

end module mod_test_f42_serde_json_serialize_fixtures
