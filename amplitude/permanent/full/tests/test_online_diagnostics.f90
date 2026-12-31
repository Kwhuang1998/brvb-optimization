program test_online_diagnostics
  use mpi
  use bvmc_precision,only:dp,i8
  use rvb_amplitude,only:unpack_amplitudes,evaluate_amplitude,reset_kernel_counters,amplitude_calls,gradient_calls
  use rvb_objective,only:objective_options_t,objective_info_t,objective_state_t,evaluate,configuration_spin_sign
  implicit none
  type(objective_options_t)::opt
  type(objective_info_t)::off,on
  real(dp)::x(6),energy_off,energy_on,g_off(6),g_on(6),s_off(6,6),s_on(6,6)
  integer::ierr,rank
  integer(i8)::na,ng
  call MPI_INIT(ierr);call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
  call exact_case([1._dp,0._dp,0._dp,0._dp,0._dp,-1._dp],.true.,1._dp)
  call exact_case([1._dp,1._dp,1._dp,1._dp,-1._dp,.7_dp],.false.,1._dp)
  call exact_case([1._dp,1._dp,0._dp,0._dp,-1._dp,1._dp],.false.,0._dp)
  x=[1._dp,0._dp,0._dp,0._dp,0._dp,-1._dp]
  opt%lx=2;opt%ly=2;opt%samples_per_rank=512;opt%burn_steps=128
  opt%stride=3;opt%seed=20261106;opt%blocks=4;opt%guide_fraction=.2_dp
  call reset_kernel_counters()
  call evaluate(.31_dp,.15_dp,x,energy_off,g_off,opt,MPI_COMM_WORLD,off,metric=s_off)
  na=amplitude_calls;ng=gradient_calls
  opt%measure_spin_structure=.true.;opt%measure_marshall_sign=.true.
  call reset_kernel_counters()
  call evaluate(.31_dp,.15_dp,x,energy_on,g_on,opt,MPI_COMM_WORLD,on,metric=s_on)
  if(.not.off%ok.or..not.on%ok)call fail('objective failure')
  if(energy_off/=energy_on.or.any(g_off/=g_on).or.any(s_off/=s_on))call fail('diagnostics changed objective')
  if(amplitude_calls/=na.or.gradient_calls/=ng)call fail('diagnostics added permanent evaluations')
  if(on%node_samples<=0)call fail('nodal test sampled no nodes')
  if(abs(abs(on%marshall_mean)-1)>1e-12_dp)call fail('positive AB violates Marshall diagnostic')
  if(abs(sum(on%spin_structure_all)-3)>1e-12_dp)call fail('S(q) sum rule')
  if(abs(on%spin_structure_all(1))>1e-12_dp)call fail('S(0)')
  if(on%spin_difference_from_stripe_stderr(2)/=0)call fail('paired stripe self difference')
  if(any(on%spin_structure_all_stderr<0))call fail('negative uncertainty')
  if(maxval(abs(on%spin_structure-on%spin_structure_all(2:4:2)))>1e-14_dp)call fail('pi cut indices')
  if(rank==0)then
    print *, 'PASS full-support nodal MPI diagnostic; same E/G/S and identical permanent counts'
    print *, 'S(q)=',on%spin_structure_all,' Marshall=',on%marshall_mean,' nodes=',on%node_samples
  end if
  call MPI_FINALIZE(ierr)
contains
  subroutine fail(message)
    character(*),intent(in)::message
    print *,'FAIL ',message
    call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
  end subroutine
  subroutine exact_case(theta,positive_ab,expected_marshall)
    real(dp),intent(in)::theta(6),expected_marshall
    logical,intent(in)::positive_ab
    real(dp),allocatable::a(:,:)
    integer::spin(4,6),lookup(0:15),masks(6),mask,k,i,j,q,l,flipped
    real(dp)::psi(6),phase,la,condition,raw(4,6),signs(6),norm,cij(4,4),term,exact(4)
    real(dp)::target(4),weighted(4),guide(6),w(6),reference_sign,angle
    complex(dp)::basis(4,4)
    logical::checkerboard_a(4),ok
    checkerboard_a=[.true.,.false.,.false.,.true.]
    do q=1,4
      do i=1,4
        angle=acos(-1._dp)*(mod(q-1,2)*mod(i-1,2)+((q-1)/2)*((i-1)/2))
        basis(q,i)=cmplx(cos(angle),sin(angle),dp)
      end do
    end do
    call unpack_amplitudes(4,theta,a)
    lookup=0;k=0
    do mask=0,15
      if(popcnt(mask)/=2)cycle
      k=k+1;lookup(mask)=k;masks(k)=mask
      do i=1,4
        spin(i,k)=merge(1,-1,btest(mask,i-1))
      end do
      call evaluate_amplitude(spin(:,k),a,la,phase,condition,ok)
      if(.not.ok)call fail('exact amplitude')
      psi(k)=0
      if(phase/=0)psi(k)=phase*exp(la)
      call configuration_spin_sign(spin(:,k),psi(k),basis,checkerboard_a,raw(:,k),signs(k))
    end do
    norm=sum(psi**2);cij=0
    do i=1,4
      do j=1,4
        do k=1,6
          if(i==j)then
            term=.75_dp*psi(k)
          else
            term=.25_dp*spin(i,k)*spin(j,k)*psi(k)
            if(spin(i,k)/=spin(j,k))then
              flipped=ieor(masks(k),ibset(ibset(0,i-1),j-1));l=lookup(flipped)
              term=term+.5_dp*psi(l)
            end if
          end if
          cij(i,j)=cij(i,j)+psi(k)*term/norm
        end do
      end do
    end do
    do q=1,4
      exact(q)=real(sum(conjg(basis(q,:))*matmul(cij,basis(q,:))),dp)/4
    end do
    target=matmul(raw,psi**2)/norm
    if(maxval(abs(target-exact))>1e-12_dp)call fail('exact spin operator vs singlet estimator')
    guide=psi**2+.2_dp*norm/6;w=psi**2/guide;guide=guide/sum(guide)
    weighted=matmul(raw,guide*w)/sum(guide*w)
    if(maxval(abs(target-weighted))>1e-12_dp)call fail('full-support weighted spin diagnostic')
    reference_sign=sum(psi**2*signs)/norm
    if(abs(reference_sign-expected_marshall)>1e-12_dp)call fail('exact Marshall reference')
    if(abs(reference_sign-sum(guide*w*signs)/sum(guide*w))>1e-12_dp)call fail('weighted Marshall sign')
    if(positive_ab.and.abs(reference_sign-1)>1e-12_dp)call fail('positive AB exact Marshall sign')
    if(positive_ab.and.count(psi==0)/=2)call fail('nodal product expected two nodes')
    if(rank==0)print *,'PASS exact 4 spin diagnostic; positive_AB=',positive_ab,' Marshall=',reference_sign
  end subroutine
end program
