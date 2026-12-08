!> Reading back the files a test case wrote, and asserting on them.
!|
!| `read_whole_file` returns a file's bytes exactly; `assert_file_equals` compares them with what
!| the case expects and shows the first difference, as text, or as hex pairs (`hex`) when the bytes
!| around it are not all text; `assert_no_file` checks that a procedure left no file behind.
!| `file_exists` and `remove_file` are the plain checks under them. They go with
!| `scratch_directory`, whose files they read; like the rest of the framework they use only the
!| intrinsic modules and `asserts`.
module file_contents
    use, intrinsic :: iso_fortran_env, only: int64
    use asserts, only: assert_true, assert_false, operator(//)
    implicit none
    private
    public :: read_whole_file, file_exists, remove_file, assert_file_equals, assert_no_file, hex

    !> How many bytes before and after the first difference `assert_file_equals` shows.
    integer, parameter :: SHOWN_BEFORE = 20, SHOWN_AFTER = 60

contains

    !> The whole content of a file, byte for byte.
    subroutine read_whole_file(filename, content, found)
        character(len=*), intent(in) :: filename
            !! Path of the file
        character(len=:), allocatable, intent(out) :: content
            !! Its bytes; empty when it does not exist
        logical, intent(out) :: found
            !! Whether it exists
        integer(int64) :: file_size
        integer :: unit, iostat

        inquire (file=filename, exist=found)
        if (.not. found) then
            allocate (character(len=0) :: content)
            return
        end if
        inquire (file=filename, size=file_size)
        allocate (character(len=file_size) :: content)
        open (newunit=unit, file=filename, access="stream", form="unformatted", status="old", action="read", &
              iostat=iostat)
        if (iostat /= 0) return
        if (file_size > 0) read (unit, iostat=iostat) content
        close (unit)
    end subroutine read_whole_file

    !> Whether a file exists.
    logical function file_exists(filename)
        character(len=*), intent(in) :: filename
        inquire (file=filename, exist=file_exists)
    end function file_exists

    !> Delete a file, if it exists.
    subroutine remove_file(filename)
        character(len=*), intent(in) :: filename
        integer :: unit, iostat

        if (.not. file_exists(filename)) return
        open (newunit=unit, file=filename, status="old", iostat=iostat)
        if (iostat == 0) close (unit, status="delete")
    end subroutine remove_file

    !> Assert that a file holds exactly `expected`, showing the first difference otherwise: the
    !| bytes from 20 before it to 60 after it, of the file and of `expected`. They are shown as
    !| text unless either holds a byte that is not printable ASCII, a tab, a line feed or a
    !| carriage return; then as hex pairs, with a `|` before the first differing byte.
    subroutine assert_file_equals(filename, expected, msg)
        character(len=*), intent(in) :: filename, expected, msg
        character(len=:), allocatable :: content
        logical :: found
        integer :: first_difference, shown_start, content_shown_end, expected_shown_end

        call read_whole_file(filename, content, found)
        if (.not. found) then
            call assert_true(.false., msg//": file '"//filename//"' does not exist")
            return
        end if
        if (len(content) == len(expected)) then
            if (content == expected) return
        end if
        first_difference = 1
        do while (first_difference <= min(len(content), len(expected)))
            if (content(first_difference:first_difference) /= expected(first_difference:first_difference)) exit
            first_difference = first_difference + 1
        end do
        shown_start = max(1, first_difference - SHOWN_BEFORE)
        content_shown_end = min(len(content), first_difference + SHOWN_AFTER)
        expected_shown_end = min(len(expected), first_difference + SHOWN_AFTER)
        if (is_text(content(shown_start:content_shown_end)) .and. is_text(expected(shown_start:expected_shown_end))) then
            call assert_true(.false., msg//": content differs from byte "//first_difference//" (length " &
                             //len(content)//", expected "//len(expected)//"): got '" &
                             //content(shown_start:content_shown_end)//"', expected '" &
                             //expected(shown_start:expected_shown_end)//"'")
        else
            call assert_true(.false., msg//": content differs from byte "//first_difference//" (length " &
                             //len(content)//", expected "//len(expected)//"): got " &
                             //hex_around(content, first_difference)//", expected " &
                             //hex_around(expected, first_difference))
        end if
    end subroutine assert_file_equals

    !> Whether every byte is printable ASCII, a tab, a line feed or a carriage return.
    pure logical function is_text(bytes)
        character(len=*), intent(in) :: bytes
        integer :: i_byte, code

        is_text = .false.
        do i_byte = 1, len(bytes)
            code = ichar(bytes(i_byte:i_byte))
            if ((code < 32 .or. code > 126) .and. code /= 9 .and. code /= 10 .and. code /= 13) return
        end do
        is_text = .true.
    end function is_text

    !> The bytes of `bytes` from 20 before `first_difference` to 60 after it as hex pairs, with a
    !| `|` before the one at `first_difference`, or at the end when `bytes` stops before it.
    pure function hex_around(bytes, first_difference) result(pairs)
        character(len=*), intent(in) :: bytes
        integer, intent(in) :: first_difference
        character(len=:), allocatable :: pairs

        pairs = hex(bytes(max(1, first_difference - SHOWN_BEFORE):min(len(bytes), first_difference - 1)))
        if (len(pairs) > 0) pairs = pairs//" "
        pairs = pairs//"|"
        if (first_difference <= len(bytes)) &
            pairs = pairs//" "//hex(bytes(first_difference:min(len(bytes), first_difference + SHOWN_AFTER)))
    end function hex_around

    !> The bytes as hex pairs separated by blanks, for a failure message: `hex("AB"//achar(0))` is
    !| `41 42 00`.
    pure function hex(bytes) result(pairs)
        character(len=*), intent(in) :: bytes
        character(len=:), allocatable :: pairs
        character(len=*), parameter :: DIGITS = "0123456789ABCDEF"
        integer :: i_byte, code

        pairs = ""
        do i_byte = 1, len(bytes)
            code = ichar(bytes(i_byte:i_byte))
            if (code < 0) code = code + 256
            pairs = pairs//DIGITS(code/16 + 1:code/16 + 1)//DIGITS(mod(code, 16) + 1:mod(code, 16) + 1)
            if (i_byte < len(bytes)) pairs = pairs//" "
        end do
    end function hex

    !> Assert that a file does not exist.
    subroutine assert_no_file(filename, msg)
        character(len=*), intent(in) :: filename, msg
        call assert_false(file_exists(filename), msg//": '"//filename//"' must not exist")
    end subroutine assert_no_file
end module file_contents
