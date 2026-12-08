!> What the children of the `f42_bit_masks` suite share: two words with special bit patterns and
!| the masks most cases work on.
!|
!| Every expected word in the suite is derived by hand from the documented layout, never from the
!| module's own formulas: flag `i` (counting from 1) is bit `mod(i - 1, 32)` of word
!| `(i - 1)/32 + 1`, least significant bit first; all 32 bits are used, so a word with bit 31 set is
!| negative; the bits past `n_bits` in the last word are zero; several masks are the columns of an
!| `(n_words, n_masks)` array, each column padded to whole words.
module mod_test_f42_bit_masks_fixtures
    use, intrinsic :: iso_fortran_env, only: int32
    implicit none
    private
    public :: ONLY_BIT_31, ALL_BITS
    public :: SAMPLE_N_BITS, SAMPLE_N_WORDS, SAMPLE_SET_FLAGS, SAMPLE_MASK, OTHER_MASK
    public :: MASK_70_N_BITS, MASK_70_N_WORDS, MASK_70

    !> Flag 32 alone: bit 31 of a word, which makes the word -2^31. Not `-huge(0_int32) - 1_int32`,
    !| which `-pedantic` flags as outside the symmetric range the standard implies.
    integer(int32), parameter :: ONLY_BIT_31 = ibset(0_int32, 31)
    !> Every bit of a word set.
    integer(int32), parameter :: ALL_BITS = -1_int32

    !> The sample mask most cases share: 40 flags in 2 words, flags 1, 2, 4, 32 | 33, 36, 40 set.
    integer(int32), parameter :: SAMPLE_N_BITS = 40_int32
    integer(int32), parameter :: SAMPLE_N_WORDS = 2_int32
    integer(int32), parameter :: SAMPLE_SET_FLAGS(7) = [1_int32, 2_int32, 4_int32, 32_int32, 33_int32, 36_int32, 40_int32]
    !| word 1: flags 1, 2, 4 -> bits 0, 1, 3 -> 1 + 2 + 8 = 11; flag 32 -> bit 31 -> 11 - 2^31 = -2147483637
    !| word 2: flags 33, 36, 40 -> bits 0, 3, 7 -> 1 + 8 + 128 = 137
    integer(int32), parameter :: SAMPLE_MASK(2) = [-2147483637_int32, 137_int32]

    !> A second operand for the binary operations: flags 2, 3, 32 | 33, 36.
    !| word 1: bits 1, 2 -> 2 + 4 = 6; bit 31 -> 6 - 2^31 = -2147483642
    !| word 2: bits 0, 3 -> 1 + 8 = 9
    integer(int32), parameter :: OTHER_MASK(2) = [-2147483642_int32, 9_int32]

    !> A mask of 70 flags in 3 words, the last one partial: flags 1, 5, 32 | 33 | 70 set.
    integer(int32), parameter :: MASK_70_N_BITS = 70_int32
    integer(int32), parameter :: MASK_70_N_WORDS = 3_int32
    !| word 1: flags 1, 5 -> bits 0, 4 -> 1 + 16 = 17; flag 32 -> bit 31 -> 17 - 2^31 = -2147483631
    !| word 2: flag 33 -> bit 0 -> 1
    !| word 3: flag 70 -> (70 - 1) = 2*32 + 5 -> bit 5 -> 32
    integer(int32), parameter :: MASK_70(3) = [-2147483631_int32, 1_int32, 32_int32]
end module mod_test_f42_bit_masks_fixtures
