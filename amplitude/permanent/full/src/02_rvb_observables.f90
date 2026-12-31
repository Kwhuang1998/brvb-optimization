! Orthogonal Sz=0 spin-basis estimators. Every finite exchange uses the full
! permanent. In particular, the four-spin estimator acts both operators
! before forming a ratio; a product of two local estimators is not used.
module rvb_observables
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use bvmc_precision, only: dp, i8, PI
  use bvmc_model_mod, only: square_model_t
  use bvmc_batched_exchange_mod, only: batched_weighted_local_energy
  use rvb_amplitude, only: evaluate_amplitude,block_factorization
  use bvmc_exchange_cache_mod, only: exchange_cache_t,build_exchange_cache
  implicit none
  private
  public :: local_observables, local_energy, dimer_local_matrix, nn_bond_indices
  public :: spin_observables, dimer_moments

  type :: ratio_cache_t
    integer(i8), allocatable :: key(:)
    real(dp), allocatable :: value(:)
    integer :: neval=0
    logical :: enabled=.true.
  end type
contains
  ! Exact aggregate exchange sums share permanent intermediates. A guarded
  ! aggregate failure falls back to individually evaluated finite exchanges.
  subroutine local_energy(model,a,spin,logabs,phase,energy_parts,ok,used_fast)
    type(square_model_t), intent(in) :: model
    real(dp), intent(in) :: a(:,:),logabs,phase
    integer, intent(in) :: spin(:)
    real(dp), intent(out) :: energy_parts(2)
    logical, intent(out) :: ok
    logical, optional, intent(out) :: used_fast
    type(exchange_cache_t) :: abcache
    type(square_model_t) :: component_model
    integer :: ids(model%nbonds),b,c
    real(dp) :: condition,bond_local(model%nbonds),value,lr
    integer :: i,j
    logical :: used_quad,ab_support
    integer :: color(model%nsite),na_up
    energy_parts=0; ok=.false.
    if(present(used_fast)) used_fast=.false.
    if(any(abs(model%bond_jex)>0.and.model%bond_kind>4)) return
    if(any(model%bond_i==model%bond_j.and.abs(model%bond_jex)>0)) then
      call local_observables(model,a,spin,logabs,phase,energy_parts,bond_local,ok)
      return
    end if
    color=modulo(model%x+model%y,2);ab_support=count(color==0)==model%nsite/2
    do j=1,model%nsite
      do i=1,model%nsite
        if(color(i)==color(j).and.a(i,j)/=0)ab_support=.false.
      end do
    end do
    ! Dense C: directly evaluate the nonzero-coupling exchanges. This is the
    ! exact per-bond permanent ratio, with the same cache and numerical guards
    ! as local_observables; skip the aggregate whose failure repeats that work.
    if(.not.ab_support)then
      call nonzero_bond_energy(model,a,spin,logabs,phase,energy_parts,ok)
      return
    end if
    if(block_factorization)then
      call build_exchange_cache(model,a,spin,logabs,phase,abcache)
      if(abcache%valid)then
        do b=1,model%nbonds
          if(model%bond_jex(b)==0)cycle
          i=model%bond_i(b);j=model%bond_j(b)
          value=0.25_dp*real(spin(i)*spin(j),dp)
          if(spin(i)/=spin(j).and.abcache%phase(i,j)/=0)then
            lr=abcache%logamp(i,j)-logabs
            if(abs(lr)>690.0_dp)exit
            value=value+0.5_dp*abcache%phase(i,j)*phase*exp(lr)
          end if
          c=1+(model%bond_kind(b)-1)/2
          energy_parts(c)=energy_parts(c)+model%bond_jex(b)*value/real(model%nsite,dp)
        end do
        if(b>model%nbonds)then
          ok=all(ieee_is_finite(energy_parts))
          if(ok)then
            if(present(used_fast))used_fast=.true.
            return
          end if
        end if
        energy_parts=0
      end if
      ! Signed AB kernels may fail the conservative all-exchange cache bound.
      ! In the small-block regime, direct finite swaps still benefit from exact
      ! support factorization and avoid paying for the dense aggregate first.
      na_up=count(spin==1.and.color==0)
      if(ab_support.and.max(na_up,model%nsite/2-na_up)<=14)then
        call nonzero_bond_energy(model,a,spin,logabs,phase,energy_parts,ok)
        return
      end if
    end if
    component_model=model; ids=[(b,b=1,model%nbonds)]
    do c=1,2
      component_model%bond_jex=model%bond_jex
      where(model%bond_kind<2*c-1.or.model%bond_kind>2*c) component_model%bond_jex=0
      if(all(component_model%bond_jex==0)) cycle
      call batched_weighted_local_energy(component_model,a,spin,logabs,phase,logabs,0.0_dp,ids, &
        energy_parts(c),condition,ok,used_quad)
      if(.not.ok) then
        call nonzero_bond_energy(model,a,spin,logabs,phase,energy_parts,ok)
        return
      end if
    end do
    ok=.true.
    if(present(used_fast)) used_fast=.true.
  end subroutine

  ! Energy-only fallback: zero-coupling bonds contribute exactly zero.  The
  ! public local_observables still evaluates every bond for callers that need
  ! its bond_local array, including those with zero Hamiltonian coupling.
  subroutine nonzero_bond_energy(model,a,spin,logabs,phase,energy_parts,ok)
    type(square_model_t), intent(in) :: model
    real(dp), intent(in) :: a(:,:),logabs,phase
    integer, intent(in) :: spin(:)
    real(dp), intent(out) :: energy_parts(2)
    logical, intent(out) :: ok
    type(ratio_cache_t) :: cache
    real(dp) :: value
    integer :: b,component
    energy_parts=0;ok=.false.
    if(size(spin)/=model%nsite.or.phase==0) return
    if(any(abs(model%bond_jex)>0.and.model%bond_kind>4)) return
    call init_cache(cache,model%nbonds)
    do b=1,model%nbonds
      if(model%bond_jex(b)==0) cycle
      call single_bond(a,spin,model%bond_i(b),model%bond_j(b),logabs,phase,cache,value,ok)
      if(.not.ok) return
      component=1+(model%bond_kind(b)-1)/2
      energy_parts(component)=energy_parts(component)+model%bond_jex(b)*value/real(model%nsite,dp)
    end do
    ok=.true.
  end subroutine nonzero_bond_energy

  subroutine nn_bond_indices(model,indices)
    type(square_model_t), intent(in) :: model
    integer, allocatable, intent(out) :: indices(:)
    integer :: b,k
    allocate(indices(count(model%bond_kind<=2)))
    k=0
    do b=1,model%nbonds
      if(model%bond_kind(b)>2) cycle
      k=k+1; indices(k)=b
    end do
  end subroutine

  subroutine init_cache(cache,estimated_size,enabled)
    type(ratio_cache_t), intent(out) :: cache
    integer, intent(in) :: estimated_size
    logical, optional, intent(in) :: enabled
    integer :: capacity
    capacity=64
    do while(capacity<4*estimated_size)
      capacity=2*capacity
    end do
    allocate(cache%key(capacity),cache%value(capacity))
    cache%key=-1_i8; cache%value=0; cache%neval=0
    if(present(enabled)) cache%enabled=enabled
  end subroutine

  subroutine amplitude_ratio(a,spin,base_logabs,base_phase,cache,ratio,ok)
    real(dp), intent(in) :: a(:,:),base_logabs,base_phase
    integer, intent(in) :: spin(:)
    type(ratio_cache_t), intent(inout) :: cache
    real(dp), intent(out) :: ratio
    logical, intent(out) :: ok
    integer(i8) :: mask
    integer :: i,slot,capacity
    real(dp) :: logabs,phase,condition,delta
    mask=0_i8; ratio=0; ok=.false.
    if(size(spin)>62.or.base_phase==0) return
    do i=1,size(spin)
      if(spin(i)==1) mask=ibset(mask,i-1)
    end do
    capacity=size(cache%key)
    slot=1+int(iand(ieor(mask,ishft(mask,-17)),int(capacity-1,i8)))
    if(cache%enabled) then
      do while(cache%key(slot)/=-1_i8)
        if(cache%key(slot)==mask) then
          ratio=cache%value(slot); ok=.true.; return
        end if
        slot=1+modulo(slot,capacity)
      end do
    end if
    call evaluate_amplitude(spin,a,logabs,phase,condition,ok)
    cache%neval=cache%neval+1
    if(.not.ok) return
    if(phase==0) then
      ratio=0
    else
      delta=logabs-base_logabs
      if(delta>log(huge(1.0_dp))-2) then
        ok=.false.; return
      end if
      ratio=(phase/base_phase)*exp(delta)
      ok=ieee_is_finite(ratio)
      if(.not.ok) return
    end if
    if(cache%enabled) then
      cache%key(slot)=mask; cache%value(slot)=ratio
    end if
  end subroutine

  pure real(dp) function diagonal_bond(spin,i,j) result(d)
    integer, intent(in) :: spin(:),i,j
    if(i==j) then
      d=0.75_dp
    else
      d=0.25_dp*real(spin(i)*spin(j),dp)
    end if
  end function

  subroutine single_bond(a,spin,i,j,logabs,phase,cache,value,ok)
    real(dp), intent(in) :: a(:,:),logabs,phase
    integer, intent(in) :: spin(:),i,j
    type(ratio_cache_t), intent(inout) :: cache
    real(dp), intent(out) :: value
    logical, intent(out) :: ok
    integer :: exchanged(size(spin))
    real(dp) :: ratio
    value=diagonal_bond(spin,i,j); ok=.true.
    if(i==j.or.spin(i)==spin(j)) return
    exchanged=spin; exchanged(i)=spin(j); exchanged(j)=spin(i)
    call amplitude_ratio(a,exchanged,logabs,phase,cache,ratio,ok)
    if(ok) value=value+0.5_dp*ratio
  end subroutine

  subroutine local_observables(model,a,spin,logabs,phase,energy_parts,bond_local,ok,evaluation_count,cache_enabled)
    type(square_model_t), intent(in) :: model
    real(dp), intent(in) :: a(:,:),logabs,phase
    integer, intent(in) :: spin(:)
    real(dp), intent(out) :: energy_parts(2),bond_local(:)
    logical, intent(out) :: ok
    integer, optional, intent(out) :: evaluation_count
    logical, optional, intent(in) :: cache_enabled
    type(ratio_cache_t) :: cache
    integer :: b,component
    energy_parts=0; bond_local=0; ok=.false.
    if(present(evaluation_count)) evaluation_count=0
    if(size(bond_local)/=model%nbonds.or.size(spin)/=model%nsite.or.phase==0) return
    ! The public two-component energy contract is specifically J1-J2, J3=0.
    if(any(abs(model%bond_jex)>0.and.model%bond_kind>4)) return
    call init_cache(cache,model%nbonds,cache_enabled)
    do b=1,model%nbonds
      call single_bond(a,spin,model%bond_i(b),model%bond_j(b),logabs,phase,cache,bond_local(b),ok)
      if(.not.ok) exit
      if(model%bond_kind(b)>4) cycle
      component=1+(model%bond_kind(b)-1)/2
      energy_parts(component)=energy_parts(component)+model%bond_jex(b)*bond_local(b)/real(model%nsite,dp)
    end do
    if(present(evaluation_count)) evaluation_count=cache%neval
  end subroutine

  ! <x| B_ij B_kl |Psi>/<x|Psi>. The spin-dependent diagonal of the
  ! second operator is evaluated on the intermediate spin configuration.
  subroutine ordered_product(a,spin,i,j,k,l,logabs,phase,cache,value,ok)
    real(dp), intent(in) :: a(:,:),logabs,phase
    integer, intent(in) :: spin(:),i,j,k,l
    type(ratio_cache_t), intent(inout) :: cache
    real(dp), intent(out) :: value
    logical, intent(out) :: ok
    integer :: s1(size(spin)),s2(size(spin))
    real(dp) :: db,dc,ratio
    db=diagonal_bond(spin,i,j); dc=diagonal_bond(spin,k,l)
    value=db*dc; ok=.true.
    if(k/=l.and.spin(k)/=spin(l)) then
      s1=spin; s1(k)=spin(l); s1(l)=spin(k)
      call amplitude_ratio(a,s1,logabs,phase,cache,ratio,ok)
      if(.not.ok) return
      value=value+0.5_dp*db*ratio
    end if
    if(i==j.or.spin(i)==spin(j)) return
    s1=spin; s1(i)=spin(j); s1(j)=spin(i)
    call amplitude_ratio(a,s1,logabs,phase,cache,ratio,ok)
    if(.not.ok) return
    value=value+0.5_dp*diagonal_bond(s1,k,l)*ratio
    if(k==l.or.s1(k)==s1(l)) return
    s2=s1; s2(k)=s1(l); s2(l)=s1(k)
    call amplitude_ratio(a,s2,logabs,phase,cache,ratio,ok)
    if(ok) value=value+0.25_dp*ratio
  end subroutine

  subroutine dimer_local_matrix(model,a,spin,logabs,phase,dimer,ok,evaluation_count,cache_enabled)
    type(square_model_t), intent(in) :: model
    real(dp), intent(in) :: a(:,:),logabs,phase
    integer, intent(in) :: spin(:)
    real(dp), intent(out) :: dimer(:,:)
    logical, intent(out) :: ok
    integer, optional, intent(out) :: evaluation_count
    logical, optional, intent(in) :: cache_enabled
    type(ratio_cache_t) :: cache
    integer, allocatable :: bonds(:)
    integer :: b,c,ib,jb,ic,jc,n
    real(dp) :: bc,cb
    call nn_bond_indices(model,bonds); n=size(bonds)
    dimer=0; ok=.false.
    if(present(evaluation_count)) evaluation_count=0
    if(size(dimer,1)/=n.or.size(dimer,2)/=n.or.phase==0) return
    call init_cache(cache,2*n*n,cache_enabled)
    do b=1,n
      ib=model%bond_i(bonds(b)); jb=model%bond_j(bonds(b))
      do c=b,n
        ic=model%bond_i(bonds(c)); jc=model%bond_j(bonds(c))
        call ordered_product(a,spin,ib,jb,ic,jc,logabs,phase,cache,bc,ok)
        if(.not.ok) exit
        if(ib==ic.or.ib==jc.or.jb==ic.or.jb==jc) then
          call ordered_product(a,spin,ic,jc,ib,jb,logabs,phase,cache,cb,ok)
          if(.not.ok) exit
          bc=0.5_dp*(bc+cb)
        end if
        dimer(b,c)=bc; dimer(c,b)=bc
      end do
      if(.not.ok) exit
    end do
    if(present(evaluation_count)) evaluation_count=cache%neval
  end subroutine

  subroutine spin_observables(model,spin,cij,sq)
    type(square_model_t), intent(in) :: model
    integer, intent(in) :: spin(:)
    real(dp), intent(out) :: cij(:,:),sq(:)
    integer :: i,j,qx,qy,q
    real(dp) :: angle,cs,sn
    do j=1,model%nsite
      do i=1,model%nsite
        cij(i,j)=0.75_dp*real(spin(i)*spin(j),dp)
      end do
    end do
    q=0
    do qy=0,model%ly-1
      do qx=0,model%lx-1
        cs=0; sn=0; q=q+1
        do i=1,model%nsite
          angle=2*PI*(real(qx*model%x(i),dp)/model%lx+real(qy*model%y(i),dp)/model%ly)
          cs=cs+real(spin(i),dp)*cos(angle); sn=sn+real(spin(i),dp)*sin(angle)
        end do
        sq(q)=0.75_dp*(cs*cs+sn*sn)/real(model%nsite,dp)
      end do
    end do
  end subroutine

  subroutine dimer_moments(model,bond_local,dimer,means,second)
    type(square_model_t), intent(in) :: model
    real(dp), intent(in) :: bond_local(:),dimer(:,:)
    real(dp), intent(out) :: means(2),second(3)
    integer, allocatable :: bonds(:)
    real(dp), allocatable :: wx(:),wy(:)
    integer :: b,i
    call nn_bond_indices(model,bonds)
    allocate(wx(size(bonds)),wy(size(bonds))); wx=0; wy=0
    do b=1,size(bonds)
      i=model%bond_i(bonds(b))
      if(model%bond_kind(bonds(b))==1) wx(b)=real((-1)**model%x(i),dp)/model%nsite
      if(model%bond_kind(bonds(b))==2) wy(b)=real((-1)**model%y(i),dp)/model%nsite
    end do
    means=[dot_product(wx,bond_local(bonds)),dot_product(wy,bond_local(bonds))]
    second=[dot_product(wx,matmul(dimer,wx)),dot_product(wy,matmul(dimer,wy)), &
      dot_product(wx,matmul(dimer,wy))]
  end subroutine
end module rvb_observables
