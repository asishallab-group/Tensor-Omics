!> What the floating-point environment of the test build does with numbers below `tiny`, for cases
!| whose expected value depends on it, in any suite.
!|
!| A build may read subnormal operands as zero (denormals-are-zero) or as themselves, and
!| `ieee_get_underflow_mode` reports only how results underflow. A case whose expected value
!| depends on the operands asks `reads_subnormal_inputs`.
module floating_point_environment
    use, intrinsic :: iso_fortran_env, only: real64, int64
    implicit none
    private
    public :: reads_subnormal_inputs

contains

    !> Whether arithmetic reads a subnormal operand as itself, decided at run time: false where the
    !| floating-point mode reads subnormal inputs as zero (denormals-are-zero, as ifx's flushing mode
    !| does; gfortran's flushes results only). A vector made only of subnormal numbers has a direction
    !| exactly when this holds, since scaled_length scales it into the normal range before any other
    !| arithmetic. The subnormal 2^-1024 is loaded from its bits so that nothing can be folded.
    logical function reads_subnormal_inputs()
        integer(int64), volatile :: bits
        real(real64), volatile :: subnormal

        bits = 1125899906842624_int64  ! 2^50: the bit pattern of 2^-1024
        subnormal = transfer(bits, 1.0_real64)
        reads_subnormal_inputs = scale(subnormal, 600) > 0.0_real64
    end function reads_subnormal_inputs
end module floating_point_environment
