module rvb_candidates
  ! Correlated energy comparisons on a fixed, strictly positive guide q0.
  ! Candidate amplitudes and every nonzero Hamiltonian bond are evaluated
  ! exactly by the real64 permanent kernels. No gradients or new samples.
  use mpi
  use bvmc_precision,only:dp
  use bvmc_model_mod,only:square_model_t,initialize_square_model
  use rvb_amplitude,only:unpack_amplitudes
  use rvb_full_support,only:weighted_raw_observables
  use rvb_objective,only:objective_bank_t
  use rvb_sampling,only:statistical_inefficiency
  use, intrinsic :: ieee_arithmetic,only:ieee_is_finite
  implicit none
  private
  public :: candidate_result_t,evaluate_candidates

  type :: candidate_result_t
    logical :: ok=.false.
    character(256) :: message=''
    real(dp) :: E_base=huge(1.0_dp),base_ess_fraction=0,seconds=0
    real(dp),allocatable :: E(:),delta_E(:),delta_SE(:),ess_fraction(:)
    logical,allocatable :: valid(:)
  end type
contains
  subroutine evaluate_candidates(bank,xcand,comm,result)
    type(objective_bank_t),intent(in) :: bank
    real(dp),intent(in) :: xcand(:,:)
    integer,intent(in) :: comm
    type(candidate_result_t),intent(out) :: result
    type(square_model_t) :: model
    integer :: rank,nproc,ierr,n,nfull,np,nc,ns,chart,j,k,flag,allflag
    integer :: signature(6),sigmin(6),sigmax(6)
    real(dp),allocatable :: theta(:),a(:,:),derivative(:),numerator(:),weight(:),residual(:)
    real(dp),allocatable :: means(:),variances(:),taus(:)
    real(dp) :: t0,nt,base_sums(3),sums(3),global_sums(3),base_mean_w,mean_w
    real(dp) :: v,hparts(3),em,var,tau,se_within,se_between
    logical :: good,same_reference

    t0=MPI_WTIME()
    call MPI_COMM_RANK(comm,rank,ierr);call MPI_COMM_SIZE(comm,nproc,ierr)
    n=bank%lx*bank%ly;nfull=n*(n-1)/2;np=size(xcand,1);nc=size(xcand,2);ns=bank%nsamples
    allocate(result%E(nc),result%delta_E(nc),result%delta_SE(nc),result%ess_fraction(nc),result%valid(nc))
    result%E=huge(1.0_dp);result%delta_E=huge(1.0_dp);result%delta_SE=huge(1.0_dp)
    result%ess_fraction=0;result%valid=.false.
    signature=[bank%lx,bank%ly,ns,bank%nparameters,np,nc]
    call MPI_ALLREDUCE(signature,sigmin,6,MPI_INTEGER,MPI_MIN,comm,ierr)
    call MPI_ALLREDUCE(signature,sigmax,6,MPI_INTEGER,MPI_MAX,comm,ierr)
    good=all(sigmin==sigmax).and.bank%ready.and.n>=2.and.n<=36.and.mod(n,2)==0
    good=good.and.bank%lx>0.and.bank%ly>0.and.ns>=2.and.nc>=1.and.bank%nparameters==np
    good=good.and.(np==nfull.or.np==nfull-1)
    good=good.and.allocated(bank%spin).and.allocated(bank%logq).and.allocated(bank%xref)
    good=good.and.allocated(bank%base_weight).and.allocated(bank%base_numerator)
    if(good)then
      good=size(bank%spin,1)==n.and.size(bank%spin,2)==ns.and.size(bank%logq)==ns
      good=good.and.size(bank%xref)==np.and.size(bank%base_weight)==ns.and.size(bank%base_numerator)==ns
    end if
    if(good)then
      good=all(ieee_is_finite(bank%xref)).and.all(ieee_is_finite(bank%logq))
      good=good.and.all(ieee_is_finite(bank%base_weight)).and.all(bank%base_weight>=0)
      good=good.and.all(ieee_is_finite(bank%base_numerator))
      good=good.and.ieee_is_finite(bank%j2).and.ieee_is_finite(bank%j3)
      good=good.and.all(abs(bank%spin)==1).and.all(sum(bank%spin,dim=1)==0)
    end if
    call collective_valid(good)
    if(.not.good)then
      result%message='invalid or inconsistent candidate-bank shapes/data';return
    end if
    nt=real(ns,dp)*nproc
    sums=[sum(bank%base_weight),sum(bank%base_weight**2),sum(bank%base_numerator)]
    call MPI_ALLREDUCE(sums,base_sums,3,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
    if(all(ieee_is_finite(base_sums)).and.base_sums(1)==0)then
      ! A thinned bank may contain only reference nodes although the full
      ! training batch has mass. Reject the comparison, not any one sample.
      result%ok=.true.;result%message='all-node bank: no baseline mass; all steps rejected'
      return
    end if
    if(.not.all(ieee_is_finite(base_sums)).or.base_sums(1)<=0.or.base_sums(2)<=0)then
      result%message='candidate bank has zero or nonfinite baseline norm';return
    end if
    result%E_base=base_sums(3)/base_sums(1);base_mean_w=base_sums(1)/nt
    result%base_ess_fraction=min(1.0_dp,(base_sums(1)/base_sums(2))*(base_sums(1)/nt))
    allocate(theta(nfull),derivative(nfull),numerator(ns),weight(ns),residual(ns))
    allocate(means(nproc),variances(nproc),taus(nproc))
    call initialize_square_model(model,bank%lx,bank%ly,bank%j2,bank%j3)
    chart=nfull-np
    do j=1,nc
      good=all(ieee_is_finite(xcand(:,j)))
      call collective_valid(good)
      if(.not.good)cycle
      same_reference=all(xcand(:,j)==bank%xref)
      call collective_valid(same_reference)
      if(same_reference)then
        ! Reuse the actual baseline observations, including any exact nodes.
        result%E(j)=result%E_base;result%delta_E(j)=0;result%delta_SE(j)=0
        result%ess_fraction(j)=result%base_ess_fraction;result%valid(j)=.true.
        cycle
      end if
      if(chart==1)then
        theta(1)=1;theta(2:)=xcand(:,j)
      else
        theta=xcand(:,j)
      end if
      if(allocated(a))deallocate(a)
      call unpack_amplitudes(n,theta,a)
      do k=1,ns
        call weighted_raw_observables(model,a,bank%spin(:,k),bank%logq(k),v,derivative,hparts,good, &
          need_gradient=.false.)
        if(.not.good)exit
        weight(k)=v*v;numerator(k)=v*sum(hparts)
        good=ieee_is_finite(weight(k)).and.ieee_is_finite(numerator(k))
        if(.not.good)exit
      end do
      ! A failed sample invalidates the WHOLE candidate on every rank. It is
      ! never omitted followed by renormalization of a surviving subset.
      call collective_valid(good)
      if(.not.good)cycle
      sums=[sum(weight),sum(weight**2),sum(numerator)]
      call MPI_ALLREDUCE(sums,global_sums,3,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      good=all(ieee_is_finite(global_sums)).and.global_sums(1)>0.and.global_sums(2)>0
      if(.not.good)cycle
      result%E(j)=global_sums(3)/global_sums(1);mean_w=global_sums(1)/nt
      result%delta_E(j)=result%E(j)-result%E_base
      result%ess_fraction(j)=min(1.0_dp,(global_sums(1)/global_sums(2))*(global_sums(1)/nt))
      ! Difference of the two ratio influence residuals preserves the strong
      ! same-configuration covariance. It remains defined at Psi_ref=0.
      residual=(numerator-result%E(j)*weight)/mean_w- &
        (bank%base_numerator-result%E_base*bank%base_weight)/base_mean_w
      good=all(ieee_is_finite(residual))
      call collective_valid(good)
      if(.not.good)cycle
      em=sum(residual)/ns;var=sum((residual-em)**2)/real(ns-1,dp)
      tau=statistical_inefficiency(residual)
      call MPI_ALLGATHER(em,1,MPI_DOUBLE_PRECISION,means,1,MPI_DOUBLE_PRECISION,comm,ierr)
      call MPI_ALLGATHER(var,1,MPI_DOUBLE_PRECISION,variances,1,MPI_DOUBLE_PRECISION,comm,ierr)
      call MPI_ALLGATHER(tau,1,MPI_DOUBLE_PRECISION,taus,1,MPI_DOUBLE_PRECISION,comm,ierr)
      se_within=sqrt(sum(variances*taus/ns))/nproc;se_between=0
      if(nproc>1)se_between=sqrt(sum((means-sum(means)/nproc)**2)/(real(nproc,dp)*(nproc-1)))
      result%delta_SE(j)=max(se_within,se_between)
      good=ieee_is_finite(result%E(j)).and.ieee_is_finite(result%delta_E(j)).and.ieee_is_finite(result%delta_SE(j))
      call collective_valid(good)
      result%valid(j)=good
    end do
    result%seconds=MPI_WTIME()-t0
    call MPI_ALLREDUCE(MPI_IN_PLACE,result%seconds,1,MPI_DOUBLE_PRECISION,MPI_MAX,comm,ierr)
    result%ok=.true.;result%message='correlated candidates evaluated; valid mask excludes failed candidates'
  contains
    subroutine collective_valid(value)
      logical,intent(inout)::value
      flag=merge(1,0,value)
      call MPI_ALLREDUCE(flag,allflag,1,MPI_INTEGER,MPI_MIN,comm,ierr)
      value=allflag==1
    end subroutine
  end subroutine evaluate_candidates
end module rvb_candidates
