module optimization_guards
  use bvmc_precision, only: dp
  use ieee_arithmetic, only: ieee_value,ieee_quiet_nan
  implicit none
  private
  public :: high_history, remember_update, assess_stop, median_value, effective_update, noise_within_cap
  type high_history
    integer :: count=0
    real(dp) :: previous_energy=0, previous_delta=0
  end type
contains
  real(dp) function median_value(values) result(med)
    real(dp), intent(in) :: values(:)
    real(dp) :: sorted(size(values)),v
    integer :: j,k,n
    sorted=values;n=size(values)
    do j=2,n
      v=sorted(j);k=j-1
      do while(k>0)
        if(sorted(k)<=v)exit
        sorted(k+1)=sorted(k);k=k-1
      enddo
      sorted(k+1)=v
    enddo
    med=.5_dp*(sorted((n+1)/2)+sorted((n+2)/2))
  end function

  logical function effective_update(x,delta)
    real(dp),intent(in)::x(:),delta(:)
    effective_update=norm2(delta)>32*epsilon(1._dp)*max(1._dp,norm2(x))
  end function

  logical function noise_within_cap(med,mx)
    real(dp),intent(in)::med,mx
    noise_within_cap=med<3.e-4_dp.and.mx<5.e-4_dp
  end function

  subroutine remember_update(history,high_stage,e)
    type(high_history), intent(inout) :: history
    logical,intent(in)::high_stage
    real(dp),intent(in)::e
    if(.not.high_stage)then
      history=high_history()
      return
    endif
    if(history%count>0)history%previous_delta=abs(e-history%previous_energy)
    history%previous_energy=e
    history%count=min(2,history%count+1)
  end subroutine

  subroutine assess_stop(history,high_stage,level,updates,minimum,e,med,mx,excess,tol,d1,d2,rule)
    type(high_history), intent(in) :: history
    logical,intent(in)::high_stage
    integer,intent(in)::level,updates,minimum
    real(dp),intent(in)::e,med,mx,excess,tol
    real(dp),intent(out)::d1,d2
    character(*),intent(out)::rule
    d1=ieee_value(0._dp,ieee_quiet_nan);d2=d1;rule='continue'
    if(history%count>=1)d1=abs(e-history%previous_energy)
    if(history%count>=2)d2=history%previous_delta
    if(.not.high_stage.or.history%count<2.or.updates<max(5,minimum))return
    if(.not.noise_within_cap(med,mx))return
    if(max(d1,d2)>=1.5e-4_dp)return
    if(excess<tol)then
      rule='gradient'
    else if(level==3.and.excess<5.e-4_dp.and.max(d1,d2)<5.e-5_dp)then
      rule='level3_plateau'
    endif
  end subroutine
end module
