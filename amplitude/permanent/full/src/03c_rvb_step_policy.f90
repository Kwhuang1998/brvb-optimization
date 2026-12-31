module rvb_step_policy
  ! Pure parameter-space policy. Sampling and candidate energies belong to
  ! rvb_candidates, and the existing SR solve supplies the base direction.
  use bvmc_precision, only: dp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: make_step_candidates,select_step
contains
  pure subroutine make_step_candidates(theta,delta,active,factors,cap,steps,x_candidates, &
                                      effective_factors,ncandidate,ok,metric,metric_radius)
    real(dp),intent(in) :: theta(:),delta(:),factors(:),cap
    logical,intent(in) :: active(:)
    real(dp),allocatable,intent(out) :: steps(:,:),x_candidates(:,:),effective_factors(:)
    integer,intent(out) :: ncandidate
    logical,intent(out) :: ok
    real(dp),optional,intent(in) :: metric(:,:),metric_radius
    real(dp) :: direction(size(theta)),work_steps(size(theta),size(factors))
    real(dp) :: work_x(size(theta),size(factors)),work_factors(size(factors))
    real(dp) :: metric_vector(size(theta)),step(size(theta)),candidate(size(theta))
    real(dp) :: max_component,norm,limit,factor,radius,quadratic,metric_scale,tolerance
    integer :: i,j,n
    logical :: duplicate

    n=size(theta);ncandidate=0;ok=.false.
    allocate(steps(n,0),x_candidates(n,0),effective_factors(0))
    if(size(delta)/=n.or.size(active)/=n.or.n<1)return
    if(.not.all(ieee_is_finite(theta)).or..not.all(ieee_is_finite(delta)))return
    if(.not.ieee_is_finite(cap).or.cap<0)return
    if(.not.all(ieee_is_finite(factors)).or.any(factors<=0))return
    radius=0
    if(present(metric_radius))radius=metric_radius
    if(.not.ieee_is_finite(radius))return
    if(radius>0)then
      if(.not.present(metric))return
      if(size(metric,1)/=n.or.size(metric,2)/=n)return
      if(.not.all(ieee_is_finite(metric)))return
    end if
    ok=.true.
    if(size(factors)==0.or.cap==0)return
    direction=delta
    where(.not.active)direction=0
    max_component=maxval(abs(direction))
    if(max_component==0)return
    norm=max_component*sqrt(sum((direction/max_component)**2))
    if(.not.ieee_is_finite(norm))then
      ok=.false.;return
    end if
    limit=min(maxval(factors),cap/norm)
    if(radius>0)then
      metric_vector=matmul(metric,direction)
      quadratic=dot_product(direction,metric_vector)
      metric_scale=sum(abs(direction*metric_vector))
      if(.not.ieee_is_finite(quadratic).or..not.ieee_is_finite(metric_scale))then
        ok=.false.;return
      end if
      tolerance=64*epsilon(1.0_dp)*max(tiny(1.0_dp),metric_scale)
      if(quadratic< -tolerance)then
        ok=.false.;return
      end if
      if(quadratic>0)limit=min(limit,radius/sqrt(quadratic))
    end if
    do i=1,size(factors)
      factor=min(factors(i),limit)
      if(factor<=0)cycle
      duplicate=.false.
      do j=1,ncandidate
        tolerance=64*epsilon(1.0_dp)*max(tiny(1.0_dp),abs(factor),abs(work_factors(j)))
        if(abs(factor-work_factors(j))<=tolerance)duplicate=.true.
      end do
      if(duplicate)cycle
      step=factor*direction;candidate=theta+step
      if(.not.all(ieee_is_finite(step)).or..not.all(ieee_is_finite(candidate)))then
        ok=.false.;return
      end if
      if(all(candidate==theta))cycle
      ncandidate=ncandidate+1
      work_steps(:,ncandidate)=step;work_x(:,ncandidate)=candidate
      work_factors(ncandidate)=factor
    end do
    steps=work_steps(:,:ncandidate);x_candidates=work_x(:,:ncandidate)
    effective_factors=work_factors(:ncandidate)
  end subroutine make_step_candidates

  pure subroutine select_step(delta_E,delta_SE,ess_fraction,valid,effective_factors, &
                             choice,z_score,min_ess_fraction)
    real(dp),intent(in) :: delta_E(:),delta_SE(:),ess_fraction(:),effective_factors(:)
    logical,intent(in) :: valid(:)
    integer,intent(out) :: choice
    real(dp),optional,intent(in) :: z_score,min_ess_fraction
    real(dp) :: z,minimum_ess,upper,best_upper,tolerance
    integer :: i,n
    choice=0;n=size(delta_E)
    if(size(delta_SE)/=n.or.size(ess_fraction)/=n.or.size(valid)/=n.or. &
       size(effective_factors)/=n)return
    z=1;minimum_ess=.5_dp
    if(present(z_score))z=z_score
    if(present(min_ess_fraction))minimum_ess=min_ess_fraction
    if(.not.ieee_is_finite(z).or.z<0)return
    if(.not.ieee_is_finite(minimum_ess).or.minimum_ess<0.or.minimum_ess>1)return
    best_upper=0
    do i=1,n
      if(.not.valid(i))cycle
      if(.not.all(ieee_is_finite([delta_E(i),delta_SE(i),ess_fraction(i),effective_factors(i)])))cycle
      if(delta_SE(i)<0.or.ess_fraction(i)<minimum_ess.or.effective_factors(i)<=0)cycle
      upper=delta_E(i)+z*delta_SE(i)
      if(.not.ieee_is_finite(upper).or.upper>=0)cycle
      if(choice==0)then
        choice=i;best_upper=upper
      else
        tolerance=64*epsilon(1.0_dp)*max(tiny(1.0_dp),abs(upper),abs(best_upper))
        if(upper<best_upper-tolerance)then
          choice=i;best_upper=upper
        else if(abs(upper-best_upper)<=tolerance)then
          if(effective_factors(i)<effective_factors(choice))then
            choice=i;best_upper=upper
          end if
        end if
      end if
    end do
  end subroutine select_step
end module rvb_step_policy
