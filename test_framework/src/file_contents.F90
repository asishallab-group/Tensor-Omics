!> Reading back the files a test case wrote, and asserting on them.
!|
!| `read_whole_file` returns a file's bytes exactly; `assert_file_equals` compares them with what
!| the case expects and shows the first difference; `assert_no_file` checks that a procedure left
!| no file behind. `file_exists` and `remove_file` are the plain checks under them. They go with
!| `scratch_directory`, whose files they read; like the rest of the framework they use only the
!| intrinsic modules and `asserts`.
module file_contents
    use, intrinsic :: iso_fortran_env, only: int64
    use asserts, only: assert_true, assert_false, operator(//)
    implicit none
    private
    public :: read_whole_file, file_exists, remove_file, assert_file_equals, assert_no_file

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

    !> Assert that a file holds exactly `expected`, showing the first difference otherwise.
    subroutine assert_file_equals(filename, expected, msg)
        character(len=*), intent(in) :: filename, expected, msg
        character(len=:), allocatable :: content
        logical :: found
        integer :: first_difference, shown_end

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
        shown_end = min(len(content), first_difference + 60)
        call assert_true(.false., msg//": content differs from byte "//first_difference//" (length " &
                         //len(content)//", expected "//len(expected)//"): got '" &
                         //content(max(1, first_difference - 20):shown_end)//"', expected '" &
                         //expected(max(1, first_difference - 20):min(len(expected), first_difference + 60))//"'")
    end subroutine assert_file_equals

    !> Assert that a file does not exist.
    subroutine assert_no_file(filename, msg)
        character(len=*), intent(in) :: filename, msg
        call assert_false(file_exists(filename), msg//": '"//filename//"' must not exist")
    end subroutine assert_no_file
end module file_contents
