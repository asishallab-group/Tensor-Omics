!> What the children of the `f42_serde_arrays` suite share: the published file layout spelled out
!| byte by byte, independently of the serde code; the arrays the ranks cases write and read; and
!| the checks that compare a file, or an array read from one, byte for byte.
!|
!| A file is an unformatted stream of int32 words and elements: the magic number 1178677808 (hex
!| 46413230), the type code (-1 integer, -2 real, -3 logical, -4 complex, a string length for
!| strings), the number of dimensions, the extents, then the elements in column-major order, with
!| nothing between them and nothing after them. An integer takes four bytes, a real eight, a
!| logical one (00 false, 01 true), a complex sixteen (real part, then imaginary part), a string
!| its length. The words and elements are in the machine's byte order, and so is every image this
!| suite builds: the layout as pinned here is the native one.
!|
!| `header_bytes` and the `*_bytes` element builders make such an image one value at a time, with
!| a scalar `transfer`; the `*_ranks_image` functions spell out the image of each `*_RANK_<n>`
!| array, element by element in column-major order. A serialize case compares the file it wrote
!| with the image; a deserialize case writes the image and compares the array it reads with the
!| named constant. The values are coded by position: element `(i, j)` of a 2-d array holds `10*i
!| + j`, so a transposition or a lost dimension shows in the first wrong value.
module mod_test_f42_serde_arrays_fixtures
    use asserts
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
    use, intrinsic :: iso_c_binding, only: c_bool
    use file_contents, only: read_whole_file
    implicit none
    private
    public :: MAGIC, INTEGER_CODE, REAL_CODE, LOGICAL_CODE, COMPLEX_CODE, MOST_NEGATIVE_INT32
    public :: SHAPE_RANK_1, SHAPE_RANK_2, SHAPE_RANK_3, SHAPE_RANK_4, SHAPE_RANK_5, SHAPE_RANK_15, SHAPE_RANK_16
    public :: INT_RANK_1, INT_RANK_2, INT_RANK_3, INT_RANK_4, INT_RANK_5
    public :: REAL_RANK_1, REAL_RANK_2, REAL_RANK_3, REAL_RANK_4, REAL_RANK_5
    public :: COMPLEX_RANK_1, COMPLEX_RANK_2, COMPLEX_RANK_3, COMPLEX_RANK_4, COMPLEX_RANK_5
    public :: LOGICAL_RANK_1, LOGICAL_RANK_2, LOGICAL_RANK_3, LOGICAL_RANK_4, LOGICAL_RANK_5
    public :: CHAR_RANK_1, CHAR_RANK_2, CHAR_RANK_3, CHAR_RANK_4, CHAR_RANK_5
    public :: N_SPECIAL_REALS, SPECIAL_REAL_BITS, SPECIAL_REAL_NAMES
    public :: int32_bytes, int64_bytes, real64_bytes, complex_bytes, flag_byte, byte_char, header_bytes, zero_bytes, hex
    public :: int_ranks_image, real_ranks_image, complex_ranks_image, logical_ranks_image, char_ranks_image
    public :: other_type_file, element_width, special_reals
    public :: assert_file_bytes, assert_same_bits_real, assert_same_bits_complex, assert_same_flags

    !> The magic number every array file starts with.
    integer(int32), parameter :: MAGIC = 1178677808
    !> The type codes of the four numeric types; a string's type code is its length.
    integer(int32), parameter :: INTEGER_CODE = -1, REAL_CODE = -2, LOGICAL_CODE = -3, COMPLEX_CODE = -4
    !> -2^31, the most negative int32. Not `-huge(0_int32) - 1_int32`, which `-pedantic` flags as
    !| outside the symmetric range the standard implies.
    integer(int32), parameter :: MOST_NEGATIVE_INT32 = ibset(0_int32, 31)

    ! The extents of the arrays the ranks cases write and read. A 2 in the first and in the last
    ! dimension, so that reading the dimensions in the wrong order moves values.
    integer(int32), parameter :: SHAPE_RANK_1(1) = [3]
    integer(int32), parameter :: SHAPE_RANK_2(2) = [2, 3]
    integer(int32), parameter :: SHAPE_RANK_3(3) = [2, 1, 2]
    integer(int32), parameter :: SHAPE_RANK_4(4) = [2, 1, 1, 2]
    integer(int32), parameter :: SHAPE_RANK_5(5) = [1, 2, 1, 1, 2]
    !> Fortran's maximum rank, the most the format holds: six elements.
    integer(int32), parameter :: SHAPE_RANK_15(15) = [2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3]
    !> One dimension more than the format holds: one element.
    integer(int32), parameter :: SHAPE_RANK_16(16) = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]

    ! Element (i, j, ...) holds the indices as digits, i first; rank 1 has a negative element.
    integer(int32), parameter :: INT_RANK_1(3) = [1, -2, 3]
    integer(int32), parameter :: INT_RANK_2(2, 3) = reshape([11, 21, 12, 22, 13, 23], SHAPE_RANK_2)
    integer(int32), parameter :: INT_RANK_3(2, 1, 2) = reshape([111, 211, 112, 212], SHAPE_RANK_3)
    integer(int32), parameter :: INT_RANK_4(2, 1, 1, 2) = reshape([1111, 2111, 1112, 2112], SHAPE_RANK_4)
    integer(int32), parameter :: INT_RANK_5(1, 2, 1, 1, 2) = reshape([11111, 12111, 11112, 12112], SHAPE_RANK_5)

    ! The same digits plus a half: exact in binary.
    real(real64), parameter :: REAL_RANK_1(3) = [1.5_real64, -2.5_real64, 3.5_real64]
    real(real64), parameter :: REAL_RANK_2(2, 3) = reshape([11.5_real64, 21.5_real64, 12.5_real64, 22.5_real64, &
                                                            13.5_real64, 23.5_real64], SHAPE_RANK_2)
    real(real64), parameter :: REAL_RANK_3(2, 1, 2) = reshape([111.5_real64, 211.5_real64, 112.5_real64, 212.5_real64], &
                                                              SHAPE_RANK_3)
    real(real64), parameter :: REAL_RANK_4(2, 1, 1, 2) = reshape([1111.5_real64, 2111.5_real64, 1112.5_real64, &
                                                                  2112.5_real64], SHAPE_RANK_4)
    real(real64), parameter :: REAL_RANK_5(1, 2, 1, 1, 2) = reshape([11111.5_real64, 12111.5_real64, 11112.5_real64, &
                                                                     12112.5_real64], SHAPE_RANK_5)

    ! The digits plus a half as the real part, their negative as the imaginary part.
    complex(real64), parameter :: COMPLEX_RANK_1(3) = [(1.5_real64, -1.0_real64), (-2.5_real64, 2.0_real64), &
                                                       (3.5_real64, -3.0_real64)]
    complex(real64), parameter :: COMPLEX_RANK_2(2, 3) = reshape([(11.5_real64, -11.0_real64), (21.5_real64, -21.0_real64), &
                                                                  (12.5_real64, -12.0_real64), (22.5_real64, -22.0_real64), &
                                                                  (13.5_real64, -13.0_real64), (23.5_real64, -23.0_real64)], &
                                                                 SHAPE_RANK_2)
    complex(real64), parameter :: COMPLEX_RANK_3(2, 1, 2) = reshape([(111.5_real64, -111.0_real64), &
                                                                     (211.5_real64, -211.0_real64), &
                                                                     (112.5_real64, -112.0_real64), &
                                                                     (212.5_real64, -212.0_real64)], SHAPE_RANK_3)
    complex(real64), parameter :: COMPLEX_RANK_4(2, 1, 1, 2) = reshape([(1111.5_real64, -1111.0_real64), &
                                                                        (2111.5_real64, -2111.0_real64), &
                                                                        (1112.5_real64, -1112.0_real64), &
                                                                        (2112.5_real64, -2112.0_real64)], SHAPE_RANK_4)
    complex(real64), parameter :: COMPLEX_RANK_5(1, 2, 1, 1, 2) = reshape([(11111.5_real64, -11111.0_real64), &
                                                                           (12111.5_real64, -12111.0_real64), &
                                                                           (11112.5_real64, -11112.0_real64), &
                                                                           (12112.5_real64, -12112.0_real64)], SHAPE_RANK_5)

    ! The two elements a transposition of the first and the last dimension swaps differ.
    logical(c_bool), parameter :: T = .true._c_bool, F = .false._c_bool
    logical(c_bool), parameter :: LOGICAL_RANK_1(3) = [T, F, T]
    logical(c_bool), parameter :: LOGICAL_RANK_2(2, 3) = reshape([T, F, F, F, T, T], SHAPE_RANK_2)
    logical(c_bool), parameter :: LOGICAL_RANK_3(2, 1, 2) = reshape([T, T, F, F], SHAPE_RANK_3)
    logical(c_bool), parameter :: LOGICAL_RANK_4(2, 1, 1, 2) = reshape([F, T, F, F], SHAPE_RANK_4)
    logical(c_bool), parameter :: LOGICAL_RANK_5(1, 2, 1, 1, 2) = reshape([T, T, F, T], SHAPE_RANK_5)

    ! Lengths 3, 5 and 10; trailing blanks, full-width strings and a string of blanks.
    character(len=3), parameter :: CHAR_RANK_1(3) = [character(len=3) :: "a", "bb", "ccc"]
    character(len=5), parameter :: CHAR_RANK_2(2, 3) = reshape([character(len=5) :: "r1c1", "r2c1", "r1c2", "r2c2", &
                                                                "r1c3", "r2c3x"], SHAPE_RANK_2)
    character(len=10), parameter :: CHAR_RANK_3(2, 1, 2) = reshape([character(len=10) :: "METHIONINE", "GLYCINE", &
                                                                    "SERINE", "LYSINE"], SHAPE_RANK_3)
    character(len=3), parameter :: CHAR_RANK_4(2, 1, 1, 2) = reshape([character(len=3) :: "a11", "b21", "", "d12"], &
                                                                     SHAPE_RANK_4)
    character(len=5), parameter :: CHAR_RANK_5(1, 2, 1, 1, 2) = reshape([character(len=5) :: "e1", " f2", "g3", "h4"], &
                                                                        SHAPE_RANK_5)

    !> The real64 values a file stores bit for bit: their bit patterns and names.
    integer(int32), parameter :: N_SPECIAL_REALS = 8
    integer(int64), parameter :: SPECIAL_REAL_BITS(N_SPECIAL_REALS) = [ &
                                 9221120237041090561_int64, & ! 7FF8000000000001: a quiet NaN with payload 1
                                 ibset(0_int64, 63), &       ! 8000000000000000: -0.0
                                 9218868437227405312_int64, & ! 7FF0000000000000: +Inf
                                 -4503599627370496_int64, &   ! FFF0000000000000: -Inf
                                 9218868437227405311_int64, & ! 7FEFFFFFFFFFFFFF: huge
                                 4503599627370496_int64, &    ! 0010000000000000: tiny, the smallest normal
                                 1_int64, &                   ! 0000000000000001: the smallest subnormal
                                 -4616189618054758400_int64]  ! BFF0000000000000: -1.0
    character(len=24), parameter :: SPECIAL_REAL_NAMES(N_SPECIAL_REALS) = [character(len=24) :: &
                                    "NaN with payload 1", "-0.0", "+Inf", "-Inf", "huge", "tiny", &
                                    "the smallest subnormal", "-1.0"]

contains

    ! ---- one value at a time ----

    !> The four bytes of an int32, in the machine's byte order.
    function int32_bytes(value) result(text)
        integer(int32), intent(in) :: value
        character(len=4) :: text

        text = transfer(value, text)
    end function int32_bytes

    !> The eight bytes of an int64 bit pattern, in the machine's byte order.
    function int64_bytes(value) result(text)
        integer(int64), intent(in) :: value
        character(len=8) :: text

        text = transfer(value, text)
    end function int64_bytes

    !> The eight bytes of a real64.
    function real64_bytes(value) result(text)
        real(real64), intent(in) :: value
        character(len=8) :: text

        text = transfer(value, text)
    end function real64_bytes

    !> The sixteen bytes of a complex: the real part, then the imaginary part.
    function complex_bytes(value) result(text)
        complex(real64), intent(in) :: value
        character(len=16) :: text

        text = real64_bytes(real(value, real64))//real64_bytes(aimag(value))
    end function complex_bytes

    !> The byte of a logical: 01 for true, 00 for false.
    function flag_byte(flag) result(text)
        logical(c_bool), intent(in) :: flag
        character(len=1) :: text

        if (flag) then
            text = achar(1)
        else
            text = achar(0)
        end if
    end function flag_byte

    !> The byte of value `code`, 0 to 255. Not `achar(code)` or `char(code)`: nvfortran 26.9 makes
    !| either, for a code not known at compile time, `code` characters long in a concatenation.
    function byte_char(code) result(text)
        integer(int32), intent(in) :: code
        character(len=1) :: text
        integer(int8) :: byte

        byte = int(merge(code - 256, code, code > 127), int8)
        text = transfer(byte, text)
    end function byte_char

    !> `n_bytes` zero bytes.
    function zero_bytes(n_bytes) result(text)
        integer(int32), intent(in) :: n_bytes
        character(len=n_bytes) :: text
        integer(int32) :: i_byte

        do i_byte = 1, n_bytes
            text(i_byte:i_byte) = achar(0)
        end do
    end function zero_bytes

    !> The header of a file of `type_code` with these extents.
    function header_bytes(type_code, extents) result(text)
        integer(int32), intent(in) :: type_code
        integer(int32), intent(in) :: extents(:)
        character(len=:), allocatable :: text
        integer(int32) :: i_extent

        text = int32_bytes(MAGIC)//int32_bytes(type_code)//int32_bytes(size(extents, kind=int32))
        do i_extent = 1, size(extents, kind=int32)
            text = text//int32_bytes(extents(i_extent))
        end do
    end function header_bytes

    !> The bytes one element of `type_code` takes.
    integer(int32) function element_width(type_code)
        integer(int32), intent(in) :: type_code

        select case (type_code)
        case (INTEGER_CODE); element_width = 4
        case (REAL_CODE); element_width = 8
        case (LOGICAL_CODE); element_width = 1
        case (COMPLEX_CODE); element_width = 16
        case default; element_width = type_code
        end select
    end function element_width

    !> A complete file of two elements of `type_code`, all bits zero, for the type-mismatch cases.
    function other_type_file(type_code) result(text)
        integer(int32), intent(in) :: type_code
        character(len=:), allocatable :: text
        integer(int32), parameter :: TWO_ELEMENTS(1) = [2]

        text = header_bytes(type_code, TWO_ELEMENTS)//zero_bytes(2*element_width(type_code))
    end function other_type_file

    !> The bytes as hex pairs, for a failure message.
    function hex(text) result(pairs)
        character(len=*), intent(in) :: text
        character(len=:), allocatable :: pairs
        character(len=*), parameter :: DIGITS = "0123456789ABCDEF"
        integer :: i_byte, code

        pairs = ""
        do i_byte = 1, len(text)
            code = ichar(text(i_byte:i_byte))
            if (code < 0) code = code + 256
            pairs = pairs//DIGITS(code/16 + 1:code/16 + 1)//DIGITS(mod(code, 16) + 1:mod(code, 16) + 1)
            if (i_byte < len(text)) pairs = pairs//" "
        end do
    end function hex

    !> The special values as reals, made from their bit patterns at run time.
    subroutine special_reals(values)
        real(real64), intent(out) :: values(N_SPECIAL_REALS)
        integer(int32) :: i_value

        do i_value = 1, N_SPECIAL_REALS
            values(i_value) = transfer(SPECIAL_REAL_BITS(i_value), values(i_value))
        end do
    end subroutine special_reals

    ! ---- the images of the ranks arrays ----

    !> The file of INT_RANK_<rank>.
    function int_ranks_image(rank) result(image)
        integer(int32), intent(in) :: rank
        character(len=:), allocatable :: image

        select case (rank)
        case (1)
            image = header_bytes(INTEGER_CODE, SHAPE_RANK_1)//int32_bytes(1)//int32_bytes(-2)//int32_bytes(3)
        case (2)
            image = header_bytes(INTEGER_CODE, SHAPE_RANK_2)//int32_bytes(11)//int32_bytes(21)//int32_bytes(12) &
                    //int32_bytes(22)//int32_bytes(13)//int32_bytes(23)
        case (3)
            image = header_bytes(INTEGER_CODE, SHAPE_RANK_3)//int32_bytes(111)//int32_bytes(211)//int32_bytes(112) &
                    //int32_bytes(212)
        case (4)
            image = header_bytes(INTEGER_CODE, SHAPE_RANK_4)//int32_bytes(1111)//int32_bytes(2111)//int32_bytes(1112) &
                    //int32_bytes(2112)
        case default
            image = header_bytes(INTEGER_CODE, SHAPE_RANK_5)//int32_bytes(11111)//int32_bytes(12111) &
                    //int32_bytes(11112)//int32_bytes(12112)
        end select
    end function int_ranks_image

    !> The file of REAL_RANK_<rank>.
    function real_ranks_image(rank) result(image)
        integer(int32), intent(in) :: rank
        character(len=:), allocatable :: image

        select case (rank)
        case (1)
            image = header_bytes(REAL_CODE, SHAPE_RANK_1)//real64_bytes(1.5_real64)//real64_bytes(-2.5_real64) &
                    //real64_bytes(3.5_real64)
        case (2)
            image = header_bytes(REAL_CODE, SHAPE_RANK_2)//real64_bytes(11.5_real64)//real64_bytes(21.5_real64) &
                    //real64_bytes(12.5_real64)//real64_bytes(22.5_real64)//real64_bytes(13.5_real64) &
                    //real64_bytes(23.5_real64)
        case (3)
            image = header_bytes(REAL_CODE, SHAPE_RANK_3)//real64_bytes(111.5_real64)//real64_bytes(211.5_real64) &
                    //real64_bytes(112.5_real64)//real64_bytes(212.5_real64)
        case (4)
            image = header_bytes(REAL_CODE, SHAPE_RANK_4)//real64_bytes(1111.5_real64)//real64_bytes(2111.5_real64) &
                    //real64_bytes(1112.5_real64)//real64_bytes(2112.5_real64)
        case default
            image = header_bytes(REAL_CODE, SHAPE_RANK_5)//real64_bytes(11111.5_real64)//real64_bytes(12111.5_real64) &
                    //real64_bytes(11112.5_real64)//real64_bytes(12112.5_real64)
        end select
    end function real_ranks_image

    !> The file of COMPLEX_RANK_<rank>.
    function complex_ranks_image(rank) result(image)
        integer(int32), intent(in) :: rank
        character(len=:), allocatable :: image

        select case (rank)
        case (1)
            image = header_bytes(COMPLEX_CODE, SHAPE_RANK_1)//real64_bytes(1.5_real64)//real64_bytes(-1.0_real64) &
                    //real64_bytes(-2.5_real64)//real64_bytes(2.0_real64)//real64_bytes(3.5_real64) &
                    //real64_bytes(-3.0_real64)
        case (2)
            image = header_bytes(COMPLEX_CODE, SHAPE_RANK_2)//real64_bytes(11.5_real64)//real64_bytes(-11.0_real64) &
                    //real64_bytes(21.5_real64)//real64_bytes(-21.0_real64)//real64_bytes(12.5_real64) &
                    //real64_bytes(-12.0_real64)//real64_bytes(22.5_real64)//real64_bytes(-22.0_real64) &
                    //real64_bytes(13.5_real64)//real64_bytes(-13.0_real64)//real64_bytes(23.5_real64) &
                    //real64_bytes(-23.0_real64)
        case (3)
            image = header_bytes(COMPLEX_CODE, SHAPE_RANK_3)//real64_bytes(111.5_real64)//real64_bytes(-111.0_real64) &
                    //real64_bytes(211.5_real64)//real64_bytes(-211.0_real64)//real64_bytes(112.5_real64) &
                    //real64_bytes(-112.0_real64)//real64_bytes(212.5_real64)//real64_bytes(-212.0_real64)
        case (4)
            image = header_bytes(COMPLEX_CODE, SHAPE_RANK_4)//real64_bytes(1111.5_real64)//real64_bytes(-1111.0_real64) &
                    //real64_bytes(2111.5_real64)//real64_bytes(-2111.0_real64)//real64_bytes(1112.5_real64) &
                    //real64_bytes(-1112.0_real64)//real64_bytes(2112.5_real64)//real64_bytes(-2112.0_real64)
        case default
            image = header_bytes(COMPLEX_CODE, SHAPE_RANK_5)//real64_bytes(11111.5_real64) &
                    //real64_bytes(-11111.0_real64)//real64_bytes(12111.5_real64)//real64_bytes(-12111.0_real64) &
                    //real64_bytes(11112.5_real64)//real64_bytes(-11112.0_real64)//real64_bytes(12112.5_real64) &
                    //real64_bytes(-12112.0_real64)
        end select
    end function complex_ranks_image

    !> The file of LOGICAL_RANK_<rank>: 01 for true, 00 for false.
    function logical_ranks_image(rank) result(image)
        integer(int32), intent(in) :: rank
        character(len=:), allocatable :: image
        character(len=1), parameter :: TRUE_BYTE = achar(1), FALSE_BYTE = achar(0)

        select case (rank)
        case (1)
            image = header_bytes(LOGICAL_CODE, SHAPE_RANK_1)//TRUE_BYTE//FALSE_BYTE//TRUE_BYTE
        case (2)
            image = header_bytes(LOGICAL_CODE, SHAPE_RANK_2)//TRUE_BYTE//FALSE_BYTE//FALSE_BYTE//FALSE_BYTE &
                    //TRUE_BYTE//TRUE_BYTE
        case (3)
            image = header_bytes(LOGICAL_CODE, SHAPE_RANK_3)//TRUE_BYTE//TRUE_BYTE//FALSE_BYTE//FALSE_BYTE
        case (4)
            image = header_bytes(LOGICAL_CODE, SHAPE_RANK_4)//FALSE_BYTE//TRUE_BYTE//FALSE_BYTE//FALSE_BYTE
        case default
            image = header_bytes(LOGICAL_CODE, SHAPE_RANK_5)//TRUE_BYTE//TRUE_BYTE//FALSE_BYTE//TRUE_BYTE
        end select
    end function logical_ranks_image

    !> The file of CHAR_RANK_<rank>: the type code is the length, each string blank-padded to it.
    function char_ranks_image(rank) result(image)
        integer(int32), intent(in) :: rank
        character(len=:), allocatable :: image

        select case (rank)
        case (1)
            image = header_bytes(3, SHAPE_RANK_1)//"a  "//"bb "//"ccc"
        case (2)
            image = header_bytes(5, SHAPE_RANK_2)//"r1c1 "//"r2c1 "//"r1c2 "//"r2c2 "//"r1c3 "//"r2c3x"
        case (3)
            image = header_bytes(10, SHAPE_RANK_3)//"METHIONINE"//"GLYCINE   "//"SERINE    "//"LYSINE    "
        case (4)
            image = header_bytes(3, SHAPE_RANK_4)//"a11"//"b21"//"   "//"d12"
        case default
            image = header_bytes(5, SHAPE_RANK_5)//"e1   "//" f2  "//"g3   "//"h4   "
        end select
    end function char_ranks_image

    ! ---- checks ----

    !> Fails unless `filename` holds exactly `expected`; shows both in hex from the first difference.
    subroutine assert_file_bytes(filename, expected, msg)
        character(len=*), intent(in) :: filename, expected, msg
        character(len=:), allocatable :: content
        logical :: found
        integer :: first_difference

        call read_whole_file(filename, content, found)
        if (.not. found) then
            call assert_true(.false., msg//": no file '"//filename//"'")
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
        call assert_true(.false., msg//": the file differs from byte "//first_difference//" (length " &
                         //len(content)//", expected "//len(expected)//"): got " &
                         //hex(content(first_difference:min(len(content), first_difference + 23)))//", expected " &
                         //hex(expected(first_difference:min(len(expected), first_difference + 23))))
    end subroutine assert_file_bytes

    !> Fails unless the reals have the same bits: NaNs and the sign of zero included.
    subroutine assert_same_bits_real(actual, expected, n, msg)
        integer(int32), intent(in) :: n
        real(real64), intent(in) :: actual(n), expected(n)
        character(len=*), intent(in) :: msg
        integer(int32) :: i_value

        do i_value = 1, n
            if (transfer(actual(i_value), 1_int64) /= transfer(expected(i_value), 1_int64)) then
                call assert_true(.false., msg//": element "//i_value//" differs: got " &
                                 //hex(real64_bytes(actual(i_value)))//", expected "//hex(real64_bytes(expected(i_value))))
                return
            end if
        end do
    end subroutine assert_same_bits_real

    !> Fails unless both parts of the complex values have the same bits.
    subroutine assert_same_bits_complex(actual, expected, n, msg)
        integer(int32), intent(in) :: n
        complex(real64), intent(in) :: actual(n), expected(n)
        character(len=*), intent(in) :: msg
        integer(int32) :: i_value

        do i_value = 1, n
            if (complex_bytes(actual(i_value)) /= complex_bytes(expected(i_value))) then
                call assert_true(.false., msg//": element "//i_value//" differs: got " &
                                 //hex(complex_bytes(actual(i_value)))//", expected " &
                                 //hex(complex_bytes(expected(i_value))))
                return
            end if
        end do
    end subroutine assert_same_bits_complex

    !> Fails unless the flags agree, each tested with `if` alone: a flag read from a file may hold
    !| any nonzero byte for true, which `.eqv.` and `==`-style comparisons do not all take as true.
    subroutine assert_same_flags(actual, expected, n, msg)
        integer(int32), intent(in) :: n
        logical(c_bool), intent(in) :: actual(n), expected(n)
        character(len=*), intent(in) :: msg
        integer(int32) :: i_flag
        logical :: actual_set, expected_set

        do i_flag = 1, n
            actual_set = .false.
            expected_set = .false.
            if (actual(i_flag)) actual_set = .true.
            if (expected(i_flag)) expected_set = .true.
            if (actual_set .neqv. expected_set) then
                call assert_true(.false., msg//": flag "//i_flag//" differs")
                return
            end if
        end do
    end subroutine assert_same_flags
end module mod_test_f42_serde_arrays_fixtures
