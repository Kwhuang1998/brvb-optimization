module rvb_sample_policy
  use bvmc_precision, only: dp
  implicit none
  private
  public :: next_sample_count
contains
  pure integer function next_sample_count(ns, ceiling, block_size, history, tolerance, stderr) result(next)
    integer, intent(in) :: ns, ceiling, block_size
    real(dp), intent(in) :: history(:), tolerance, stderr
    real(dp) :: span
    integer :: middle
    next=ns
    if(ns>=ceiling.or.size(history)<5)return
    span=maxval(history(size(history)-4:))-minval(history(size(history)-4:))
    ! This promotes the sampling budget, never certifies convergence.
    if(span>=max(5*tolerance,6*stderr))return
    middle=max(block_size,((2*ceiling/5)/block_size)*block_size)
    next=ceiling
    if(ns<middle)next=middle
  end function
end module
