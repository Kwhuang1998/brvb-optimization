module rvb_lbfgs
  use bvmc_precision, only: dp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer, parameter, public :: LBFGS_MEMORY=10
  real(dp), parameter :: CURVATURE_TOL=1.0e-10_dp
  character(len=*), parameter :: CHECKPOINT_TAG='RVB_LBFGS_V1'

  type, public :: lbfgs_state_t
    integer :: nfull=0, n=0, memory=0, nstored=0, head=0
    logical :: has_previous=.false.
    integer, allocatable :: indices(:)
    real(dp), allocatable :: s(:,:), y(:,:), rho(:)
    real(dp), allocatable :: theta_previous(:), gradient_previous(:)
  end type lbfgs_state_t

  public :: lbfgs_init, lbfgs_propose, lbfgs_reset, lbfgs_write, lbfgs_read

contains

  subroutine lbfgs_init(state,active,ok,memory)
    type(lbfgs_state_t), intent(inout) :: state
    logical, intent(in) :: active(:)
    logical, intent(out) :: ok
    integer, intent(in), optional :: memory
    type(lbfgs_state_t) :: fresh
    integer :: i,k,m
    ok=.false.; m=LBFGS_MEMORY
    if (present(memory)) m=memory
    if (size(active)<1 .or. count(active)<1 .or. m<1) return
    fresh%nfull=size(active); fresh%n=count(active); fresh%memory=m
    allocate(fresh%indices(fresh%n),fresh%s(fresh%n,m),fresh%y(fresh%n,m),fresh%rho(m))
    allocate(fresh%theta_previous(fresh%n),fresh%gradient_previous(fresh%n))
    k=0
    do i=1,fresh%nfull
      if (.not.active(i)) cycle
      k=k+1; fresh%indices(k)=i
    end do
    call lbfgs_reset(fresh)
    state=fresh; ok=.true.
  end subroutine lbfgs_init

  subroutine lbfgs_reset(state)
    type(lbfgs_state_t), intent(inout) :: state
    state%nstored=0; state%head=0; state%has_previous=.false.
    if (allocated(state%s)) state%s=0.0_dp
    if (allocated(state%y)) state%y=0.0_dp
    if (allocated(state%rho)) state%rho=0.0_dp
    if (allocated(state%theta_previous)) state%theta_previous=0.0_dp
    if (allocated(state%gradient_previous)) state%gradient_previous=0.0_dp
  end subroutine lbfgs_reset

  ! The caller supplies the CURRENT covariance gradient
  !   g_i = 2 (<O_i E_loc> - <O_i><E_loc>)
  ! from freshly equilibrated Monte Carlo samples at theta. This module neither
  ! reuses samples nor computes/changes that estimator. Consecutive noisy
  ! gradients form y; positive-curvature filtering is numerical protection,
  ! not a stationarity test or a guarantee of stochastic energy reduction.
  !
  ! This is a fixed-eta stochastic L-BFGS proposal with a Euclidean step cap.
  ! It does not perform a deterministic Wolfe line search or convergence test.
  ! The next call must supply the ACTUAL accepted parameters, so rejected or
  ! modified proposals never become fictitious displacement pairs.
  ! Two-loop recursion and ring indexing are adapted from the locally tested
  ! work/dmngb_reweight_20260924/src/09_bvmc_lbfgs.f90 implementation.
  subroutine lbfgs_propose(state,theta,grad,eta,max_step,delta,ok,pair_accepted,used_fallback,clipped)
    type(lbfgs_state_t), intent(inout) :: state
    real(dp), intent(in) :: theta(:),grad(:),eta,max_step
    real(dp), intent(out) :: delta(:)
    logical, intent(out) :: ok
    logical, intent(out), optional :: pair_accepted,used_fallback,clipped
    real(dp), allocatable :: x(:),g(:),q(:),r(:),alpha(:)
    real(dp) :: beta,gamma,sty,yty,gmax,rmax,rscaled,limit,descent
    integer :: j,idx
    logical :: accepted,fallback,limited

    ok=.false.; delta=0.0_dp
    if (present(pair_accepted)) pair_accepted=.false.
    if (present(used_fallback)) used_fallback=.false.
    if (present(clipped)) clipped=.false.
    if (.not.valid_shape(state)) return
    if (size(theta)/=state%nfull .or. size(grad)/=state%nfull .or. size(delta)/=state%nfull) return
    if (.not.all(ieee_is_finite(theta)) .or. .not.all(ieee_is_finite(grad))) return
    if (.not.ieee_is_finite(eta) .or. .not.ieee_is_finite(max_step)) return
    if (eta<=0.0_dp .or. max_step<=0.0_dp) return
    x=theta(state%indices); g=grad(state%indices)
    accepted=.false.; fallback=.false.; limited=.false.
    if (state%has_previous) &
      call push_pair(state,x-state%theta_previous,g-state%gradient_previous,accepted)

    allocate(q(state%n),r(state%n),alpha(state%nstored))
    q=g
    do j=1,state%nstored
      idx=1+modulo(state%head-j,state%memory)
      alpha(j)=state%rho(idx)*dot_product(state%s(:,idx),q)
      q=q-alpha(j)*state%y(:,idx)
    end do
    gamma=1.0_dp
    if (state%nstored>0) then
      sty=dot_product(state%s(:,state%head),state%y(:,state%head))
      yty=dot_product(state%y(:,state%head),state%y(:,state%head))
      if (ieee_is_finite(sty).and.ieee_is_finite(yty)) then
        if (sty>0.0_dp.and.yty>tiny(1.0_dp)) gamma=sty/yty
      end if
      if (.not.ieee_is_finite(gamma).or.gamma<=0.0_dp) gamma=1.0_dp
    end if
    r=gamma*q
    do j=state%nstored,1,-1
      idx=1+modulo(state%head-j,state%memory)
      beta=state%rho(idx)*dot_product(state%y(:,idx),r)
      r=r+state%s(:,idx)*(alpha(j)-beta)
    end do
    r=-r

    ! A scaled dot product checks descent without overflowing for large finite
    ! gradients. An unusable history falls back to -g and is discarded.
    gmax=maxval(abs(g))
    if (.not.all(ieee_is_finite(r))) then
      fallback=.true.
    else if (gmax>0.0_dp) then
      rmax=maxval(abs(r))
      if (rmax==0.0_dp) then
        fallback=.true.
      else
        descent=dot_product(g/gmax,r/rmax)
        fallback=(.not.ieee_is_finite(descent)).or.descent>=0.0_dp
      end if
    end if
    if (fallback) then
      call lbfgs_reset(state)
      accepted=.false.
      r=-g
    end if
    if (gmax==0.0_dp) r=0.0_dp

    ! Apply eta and the norm cap in scaled form: eta*r need not be representable
    ! before clipping, even when its final capped value is perfectly finite.
    rmax=maxval(abs(r))
    if (rmax>0.0_dp) then
      rscaled=sqrt(sum((r/rmax)**2))
      limit=max_step/rscaled
      if (eta>1.0_dp) then
        limited=rmax>limit/eta
      else
        limited=rmax*eta>limit
      end if
      if (limited) then
        r=(r/rmax)*limit
      else
        r=eta*r
      end if
    end if
    if (.not.all(ieee_is_finite(r))) return
    ! This also guards against a direction that underflows entirely to zero.
    ! A zero step is returned without inventing a convergence status.
    delta(state%indices)=r
    state%theta_previous=x; state%gradient_previous=g; state%has_previous=.true.
    if (present(pair_accepted)) pair_accepted=accepted
    if (present(used_fallback)) used_fallback=fallback
    if (present(clipped)) clipped=limited
    ok=.true.
  end subroutine lbfgs_propose

  subroutine push_pair(state,s,y,accepted)
    type(lbfgs_state_t), intent(inout) :: state
    real(dp), intent(in) :: s(:),y(:)
    logical, intent(out) :: accepted
    real(dp) :: sty,smax,ymax,snorm,ynorm,cosine,rho
    accepted=.false.
    if (.not.all(ieee_is_finite(s)).or..not.all(ieee_is_finite(y))) return
    smax=maxval(abs(s)); ymax=maxval(abs(y))
    if (smax==0.0_dp.or.ymax==0.0_dp) return
    snorm=sqrt(sum((s/smax)**2)); ynorm=sqrt(sum((y/ymax)**2))
    cosine=dot_product(s/smax,y/ymax)/(snorm*ynorm)
    if (.not.ieee_is_finite(cosine).or.cosine<=CURVATURE_TOL) return
    sty=dot_product(s,y)
    if (.not.ieee_is_finite(sty).or.sty<=tiny(1.0_dp)) return
    rho=1.0_dp/sty
    if (.not.ieee_is_finite(rho).or.rho<=0.0_dp) return
    state%head=1+modulo(state%head,state%memory)
    state%s(:,state%head)=s; state%y(:,state%head)=y; state%rho(state%head)=rho
    state%nstored=min(state%nstored+1,state%memory)
    accepted=.true.
  end subroutine push_pair

  logical function valid_shape(state) result(valid)
    type(lbfgs_state_t), intent(in) :: state
    integer :: i
    valid=.false.
    if (state%n<1.or.state%nfull<state%n.or.state%memory<1) return
    if (state%nstored<0.or.state%nstored>state%memory) return
    if (state%nstored==0) then
      if (state%head/=0) return
    else
      if (state%head<1.or.state%head>state%memory) return
      if (state%nstored<state%memory.and.state%head/=state%nstored) return
    end if
    if (.not.allocated(state%indices).or..not.allocated(state%s).or..not.allocated(state%y)) return
    if (.not.allocated(state%rho).or..not.allocated(state%theta_previous)) return
    if (.not.allocated(state%gradient_previous)) return
    if (size(state%indices)/=state%n.or.size(state%rho)/=state%memory) return
    if (size(state%s,1)/=state%n.or.size(state%s,2)/=state%memory) return
    if (size(state%y,1)/=state%n.or.size(state%y,2)/=state%memory) return
    if (size(state%theta_previous)/=state%n.or.size(state%gradient_previous)/=state%n) return
    if (any(state%indices<1).or.any(state%indices>state%nfull)) return
    do i=2,state%n
      if (state%indices(i)<=state%indices(i-1)) return
    end do
    valid=.true.
  end function valid_shape

  ! Unit-based formatted persistence composes with the driver's rank checkpoint.
  ! ES26.17E3 preserves every binary64 value on a same-compiler round trip.
  subroutine lbfgs_write(state,unit,ok)
    type(lbfgs_state_t), intent(in) :: state
    integer, intent(in) :: unit
    logical, intent(out) :: ok
    integer :: ios,j
    ok=.false.
    if (.not.valid_shape(state)) return
    write(unit,'(a)',iostat=ios) CHECKPOINT_TAG
    if (ios/=0) return
    write(unit,*,iostat=ios) state%nfull,state%n,state%memory,state%nstored,state%head,state%has_previous
    if (ios/=0) return
    write(unit,*,iostat=ios) state%indices
    if (ios/=0) return
    write(unit,'(*(es26.17e3,1x))',iostat=ios) state%theta_previous
    if (ios/=0) return
    write(unit,'(*(es26.17e3,1x))',iostat=ios) state%gradient_previous
    if (ios/=0) return
    write(unit,'(*(es26.17e3,1x))',iostat=ios) state%rho
    if (ios/=0) return
    do j=1,state%memory
      write(unit,'(*(es26.17e3,1x))',iostat=ios) state%s(:,j)
      if (ios/=0) return
      write(unit,'(*(es26.17e3,1x))',iostat=ios) state%y(:,j)
      if (ios/=0) return
    end do
    ok=.true.
  end subroutine lbfgs_write

  subroutine lbfgs_read(state,unit,ok)
    type(lbfgs_state_t), intent(inout) :: state
    integer, intent(in) :: unit
    logical, intent(out) :: ok
    type(lbfgs_state_t) :: saved
    character(len=40) :: tag
    integer :: ios,j,idx
    real(dp) :: sty
    ok=.false.
    read(unit,'(a)',iostat=ios) tag
    if (ios/=0) return
    if (trim(tag)/=CHECKPOINT_TAG) return
    read(unit,*,iostat=ios) saved%nfull,saved%n,saved%memory,saved%nstored,saved%head,saved%has_previous
    if (ios/=0) return
    if (saved%n<1.or.saved%nfull<saved%n.or.saved%memory<1) return
    if (saved%nstored<0.or.saved%nstored>saved%memory) return
    allocate(saved%indices(saved%n),saved%s(saved%n,saved%memory),saved%y(saved%n,saved%memory))
    allocate(saved%rho(saved%memory),saved%theta_previous(saved%n),saved%gradient_previous(saved%n))
    read(unit,*,iostat=ios) saved%indices
    if (ios/=0) return
    read(unit,*,iostat=ios) saved%theta_previous
    if (ios/=0) return
    read(unit,*,iostat=ios) saved%gradient_previous
    if (ios/=0) return
    read(unit,*,iostat=ios) saved%rho
    if (ios/=0) return
    do j=1,saved%memory
      read(unit,*,iostat=ios) saved%s(:,j)
      if (ios/=0) return
      read(unit,*,iostat=ios) saved%y(:,j)
      if (ios/=0) return
    end do
    if (.not.valid_shape(saved)) return
    if (.not.all(ieee_is_finite(saved%theta_previous))) return
    if (.not.all(ieee_is_finite(saved%gradient_previous))) return
    if (.not.all(ieee_is_finite(saved%s)).or..not.all(ieee_is_finite(saved%y))) return
    if (.not.all(ieee_is_finite(saved%rho))) return
    do j=1,saved%nstored
      idx=1+modulo(saved%head-j,saved%memory)
      sty=dot_product(saved%s(:,idx),saved%y(:,idx))
      if (.not.ieee_is_finite(sty).or.sty<=tiny(1.0_dp).or.saved%rho(idx)<=0.0_dp) return
      if (abs(saved%rho(idx)*sty-1.0_dp)>1.0e-12_dp) return
    end do
    if (.not.saved%has_previous.and.saved%nstored/=0) return
    state=saved; ok=.true.
  end subroutine lbfgs_read

end module rvb_lbfgs
