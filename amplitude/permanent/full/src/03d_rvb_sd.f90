module rvb_sd
  ! Ordinary steepest descent with the adjacent-gradient cosine rule.
  ! The bounded nominal learning rate and optional Euclidean clipping are
  ! separate: clipping does not alter the rate used in the next cosine update.
  use bvmc_precision,only:dp
  use, intrinsic :: ieee_arithmetic,only:ieee_is_finite
  implicit none
  private
  type,public::sd_state_t
    logical::has_previous=.false.
    real(dp)::rate=0
    logical,allocatable::active(:)
    real(dp),allocatable::previous_gradient(:)
  end type
  public::sd_init,sd_reset,sd_propose,sd_write,sd_read,angle_update_rate
contains
  subroutine sd_init(state,active,eta,ok)
    type(sd_state_t),intent(out)::state
    logical,intent(in)::active(:)
    real(dp),intent(in)::eta
    logical,intent(out)::ok
    ok=size(active)>0.and.any(active).and.ieee_is_finite(eta).and.eta>0
    if(.not.ok)return
    state%active=active;allocate(state%previous_gradient(size(active)))
    call sd_reset(state,eta)
  end subroutine
  subroutine sd_reset(state,eta)
    type(sd_state_t),intent(inout)::state
    real(dp),optional,intent(in)::eta
    state%has_previous=.false.
    if(allocated(state%previous_gradient))state%previous_gradient=0
    if(present(eta))state%rate=eta
  end subroutine
  subroutine angle_update_rate(state,gradient,accel,eta_min,eta_max,cosine,ok)
    type(sd_state_t),intent(inout)::state
    real(dp),intent(in)::gradient(:),accel,eta_min,eta_max
    real(dp),intent(out)::cosine
    logical,intent(out)::ok
    real(dp)::g(size(gradient)),gm,pm,gn,pn,next_rate
    ok=.false.;cosine=0
    if(.not.allocated(state%active).or..not.allocated(state%previous_gradient))return
    if(size(gradient)/=size(state%active))return
    if(.not.all(ieee_is_finite(gradient)))return
    if(.not.all(ieee_is_finite([accel,eta_min,eta_max,state%rate])))return
    if(accel<=0.or.accel>=1.or.eta_min<=0.or.eta_max<eta_min)return
    g=gradient;where(.not.state%active)g=0
    gm=maxval(abs(g));next_rate=state%rate
    if(state%has_previous)then
      pm=maxval(abs(state%previous_gradient))
      if(gm>0.and.pm>0)then
        gn=sqrt(sum((g/gm)**2));pn=sqrt(sum((state%previous_gradient/pm)**2))
        cosine=dot_product(g/gm,state%previous_gradient/pm)/(gn*pn)
        cosine=max(-1._dp,min(1._dp,cosine))
      end if
      next_rate=next_rate*(1._dp+accel*cosine)
    end if
    next_rate=min(eta_max,max(eta_min,next_rate))
    state%rate=next_rate;state%previous_gradient=g;state%has_previous=.true.;ok=.true.
  end subroutine
  subroutine sd_propose(state,gradient,accel,eta_min,eta_max,max_step,delta,cosine,clip_scale,ok)
    type(sd_state_t),intent(inout)::state
    real(dp),intent(in)::gradient(:),accel,eta_min,eta_max,max_step
    real(dp),intent(out)::delta(:),cosine,clip_scale
    logical,intent(out)::ok
    real(dp)::g(size(gradient)),gm,gn,applied_rate
    ok=.false.;delta=0;cosine=0;clip_scale=1
    if(size(delta)/=size(gradient).or..not.ieee_is_finite(max_step).or.max_step<0)return
    call angle_update_rate(state,gradient,accel,eta_min,eta_max,cosine,ok)
    if(.not.ok)return
    g=gradient;where(.not.state%active)g=0
    gm=maxval(abs(g));applied_rate=state%rate
    if(gm>0.and.max_step>0)then
      gn=sqrt(sum((g/gm)**2))
      applied_rate=min(applied_rate,(max_step/gm)/gn)
    end if
    clip_scale=applied_rate/state%rate
    delta=-applied_rate*g
    if(.not.all(ieee_is_finite(delta)))then
      ok=.false.;return
    end if
    ok=.true.
  end subroutine
  subroutine sd_write(state,unit,ok)
    type(sd_state_t),intent(in)::state
    integer,intent(in)::unit
    logical,intent(out)::ok
    integer::ios
    ok=.false.
    if(.not.allocated(state%active).or..not.allocated(state%previous_gradient))return
    write(unit,'(a)',iostat=ios)'RVB_SD_V1'
    if(ios/=0)return
    write(unit,'(i0,1x,l1,1x,es25.16)',iostat=ios)size(state%active),state%has_previous,state%rate
    if(ios/=0)return
    write(unit,*,iostat=ios)state%active
    if(ios/=0)return
    write(unit,'(*(es25.16,1x))',iostat=ios)state%previous_gradient
    ok=ios==0
  end subroutine
  subroutine sd_read(state,unit,ok)
    type(sd_state_t),intent(inout)::state
    integer,intent(in)::unit
    logical,intent(out)::ok
    integer::n,ios
    logical::has_previous
    logical,allocatable::active(:)
    real(dp)::rate
    real(dp),allocatable::gradient(:)
    character(32)::tag
    ok=.false.
    if(.not.allocated(state%active))return
    read(unit,'(a)',iostat=ios)tag
    if(ios/=0.or.trim(tag)/='RVB_SD_V1')return
    read(unit,*,iostat=ios)n,has_previous,rate
    if(ios/=0.or.n/=size(state%active))return
    allocate(active(n),gradient(n))
    read(unit,*,iostat=ios)active
    if(ios/=0)return
    if(any(active.neqv.state%active))return
    read(unit,*,iostat=ios)gradient
    if(ios/=0)return
    if(.not.ieee_is_finite(rate).or.rate<=0.or..not.all(ieee_is_finite(gradient)))return
    state%rate=rate;state%has_previous=has_previous;state%previous_gradient=gradient;ok=.true.
  end subroutine
end module
