program check_guards
  use bvmc_precision, only: dp
  use optimization_guards
  implicit none
  type(high_history)::history
  character(40)::rule
  real(dp)::d1,d2
  real(dp),parameter::e0=-.5_dp
  if(median_value([0.09_dp,0.02_dp,0.04_dp])/=.04_dp)error stop 'odd median'
  if(abs(median_value([0.12_dp,0.06_dp,0.19_dp,0.02_dp])-.09_dp)>1.e-14_dp)error stop 'even median'
  if(effective_update([1._dp,1._dp],[0._dp,1.e-16_dp]))error stop 'zero step counted'
  if(.not.effective_update([1._dp,1._dp],[0._dp,1.e-4_dp]))error stop 'finite step lost'
  call remember_update(history,.true.,e0)
  call assert_rule(1,8,0.0_dp,e0,0._dp,0._dp,.true.,'continue')
  call remember_update(history,.true.,e0-1.e-5_dp)
  call assert_rule(1,4,0.0_dp,e0,0._dp,0._dp,.true.,'continue')
  call assert_rule(1,5,4.e-4_dp,e0,0._dp,0._dp,.true.,'gradient')
  call assert_rule(1,5,4.e-4_dp,e0,3.e-4_dp,4.e-4_dp,.true.,'continue')
  call assert_rule(1,5,4.e-4_dp,e0,1.e-4_dp,5.e-4_dp,.true.,'continue')
  call assert_rule(1,5,4.e-4_dp,e0,0._dp,0._dp,.false.,'continue')
  call assert_rule(3,5,4.e-4_dp,e0,0._dp,0._dp,.true.,'level3_plateau')
  call assert_rule(3,5,4.e-4_dp,e0+.0001_dp,0._dp,0._dp,.true.,'continue')
  call assert_rule(3,5,2.e-4_dp,e0+.0001_dp,0._dp,0._dp,.true.,'gradient')
  call remember_update(history,.true.,e0-.0004_dp)
  call assert_rule(1,6,1.e-8_dp,e0-.0004_dp,0._dp,0._dp,.true.,'continue')
  call remember_update(history,.false.,e0)
  if(history%count/=0)error stop 'low-stage history'
  print '(a)','PASS: true update count, consecutive high-stage plateau, noise caps, strict and Level-3 fallback.'
contains
  subroutine assert_rule(level,updates,excess,e,med,mx,high,want)
    integer,intent(in)::level,updates
    real(dp),intent(in)::excess,e,med,mx
    logical,intent(in)::high
    character(*),intent(in)::want
    call assess_stop(history,high,level,updates,1,e,med,mx,excess,merge(3.e-4_dp,5.e-4_dp,level==3),d1,d2,rule)
    if(rule/=want)then
      print *,level,updates,e,excess,d1,d2,rule,want
      error stop 'gradient gate mismatch'
    endif
  end subroutine
end program
