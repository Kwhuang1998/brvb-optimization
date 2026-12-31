module rvb_objective
  ! Full-support importance sampling for a real projected RVB wavefunction.
  ! The pilot guide is frozen during each call. It changes the sampling
  ! distribution only: neither its value nor its derivatives enter G or S.
  use mpi
  use bvmc_precision, only: dp,i8
  use bvmc_model_mod, only: square_model_t,initialize_square_model
  use rvb_amplitude, only: unpack_amplitudes,evaluate_amplitude
  use rvb_full_support, only: weighted_raw_observables
  use rvb_sampling, only: statistical_inefficiency
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use rvb_timing
  implicit none
  private
  public :: objective_options_t,objective_info_t,objective_state_t,objective_bank_t
  public :: evaluate,evaluate_objective,configuration_spin_sign

  type :: objective_options_t
    integer :: samples_per_rank=500,burn_steps=360,stride=18,seed=20261028
    integer :: lx=6,ly=6,pilot_samples=32,blocks=4
    integer :: bank_samples_per_rank=0
    real(dp) :: guide_fraction=0.05_dp
    logical :: compute_gradient=.true.
    logical :: measure_spin_structure=.false.,measure_marshall_sign=.false.
  end type

  type :: objective_info_t
    logical :: ok=.false.,gradient_computed=.false.
    character(256) :: message=''
    real(dp) :: energy_stderr=huge(1.0_dp),effective_samples=0,acceptance=0
    real(dp) :: energy_parts(3)=0,mean_weight=0,log_floor=0,autocorrelation_time=1
    real(dp) :: pilot_seconds=0,sampling_seconds=0,statistics_seconds=0,total_seconds=0
    real(dp),allocatable :: gradient_stderr(:),spin_structure(:),spin_structure_stderr(:)
    real(dp),allocatable :: spin_structure_all(:),spin_structure_all_stderr(:),spin_difference_from_stripe_stderr(:)
    real(dp),allocatable :: spin_difference_from_neel_stderr(:)
    real(dp) :: marshall_mean=0,marshall_stderr=0
    logical :: spin_structure_measured=.false.,marshall_sign_measured=.false.
    integer(i8) :: node_samples=0_i8,number_samples=0_i8
  end type

  type :: objective_state_t
    integer,allocatable :: spin(:),rng(:)
    integer :: calls=0
  end type

  ! A small in-memory, equally weighted subset of draws from the frozen guide.
  ! It never contains per-sample derivative matrices or consumes an RNG draw.
  type :: objective_bank_t
    logical :: ready=.false.
    integer :: lx=0,ly=0,nsamples=0,nparameters=0
    real(dp) :: j2=0,j3=0,log_floor=0
    integer,allocatable :: spin(:,:),sample_index(:)
    real(dp),allocatable :: xref(:),logq(:),base_weight(:),base_numerator(:)
  end type

  interface evaluate
    module procedure evaluate_objective
  end interface

contains

  subroutine evaluate_objective(j2,j3,x,energy,gradient,options,comm,info,state,metric,mean_derivative,bank)
    real(dp),intent(in) :: j2,j3,x(:)
    real(dp),intent(out) :: energy,gradient(:)
    type(objective_options_t),intent(in) :: options
    integer,intent(in) :: comm
    type(objective_info_t),intent(out) :: info
    type(objective_state_t),optional,target,intent(inout) :: state
    real(dp),optional,intent(out) :: metric(:,:),mean_derivative(:)
    type(objective_bank_t),optional,intent(out)::bank
    type(objective_state_t),target :: local_state
    type(objective_state_t),pointer :: chain
    type(square_model_t) :: model
    real(dp),allocatable :: theta(:),a(:,:),pilot_log(:),values(:),weights(:),hvalues(:),dvalues(:,:)
    real(dp),allocatable :: residual(:),mu(:),cross(:),full_derivative(:),gram(:,:)
    real(dp),allocatable :: chain_means(:),chain_vars(:),chain_taus(:),gblock(:),gsum(:),gsq(:),gchain(:),gc2(:)
    integer,allocatable :: caller_rng(:),seed_rng(:),pilot_spin(:),failure_spin(:)
    complex(dp),allocatable :: spin_basis(:,:)
    logical,allocatable :: checkerboard_a(:)
    real(dp),allocatable :: diag_blocks(:,:),diag_values(:),diag_mean(:),diag_sum(:),diag_square(:),diag_chain(:),diag_chain2(:)
    real(dp),allocatable :: diag_stderr(:)
    real(dp) :: raw_marshall,angle
    integer :: ndiag,nsq,kq,site,block_index,nstats,stripe_index,neel_index
    character(160)::failure_stage
    integer :: rank,nproc,ierr,n,nfull,np,ns,i,k,ib,lo,hi,bs,nrng,chart,local_flag,global_flag
    integer :: accepted,attempted,ac,at,nbank,jbank
    integer(i8) :: nodes,total_nodes,counts(2),global_counts(2)
    real(dp) :: stamp_total(2),stamp_stage(2)
    real(dp) :: la,phase,condition,logq,local_max,global_max,local_sum,global_sum,log_floor
    real(dp) :: v,hparts(3),totals(5),global_totals(5),part_sum(3),mean_w,nt,mean_w2
    real(dp) :: em,var,tau,se_within,se_between,nb,mean_tau,t_start,t_phase,timings(4)
    logical :: ok,rng_active,need_gradient
    logical :: mpi_message_pending
    integer :: mpi_probe_status(MPI_STATUS_SIZE)

    call timing_reset();call timing_start(stamp_total)
    t_start=MPI_WTIME();energy=huge(1.0_dp);gradient=0
    if(present(metric))metric=0
    if(present(mean_derivative))mean_derivative=0
    call MPI_COMM_RANK(comm,rank,ierr);call MPI_COMM_SIZE(comm,nproc,ierr)
    n=options%lx*options%ly;nfull=n*(n-1)/2;np=size(x);ns=options%samples_per_rank
    allocate(info%gradient_stderr(np));info%gradient_stderr=huge(1.0_dp)
    rng_active=.false.;need_gradient=options%compute_gradient;nbank=0;jbank=1
    ok=n>=2.and.mod(n,2)==0.and.n<=36.and.options%lx>0.and.options%ly>0
    ok=ok.and.(np==nfull.or.np==nfull-1).and.size(gradient)==np
    ok=ok.and.ns>=8.and.options%blocks>=2.and.options%blocks<=ns
    if(options%measure_spin_structure)ok=ok.and.mod(options%lx,2)==0
    if(options%blocks>0)ok=ok.and.mod(ns,options%blocks)==0
    ok=ok.and.options%bank_samples_per_rank>=0.and.options%bank_samples_per_rank/=1
    ok=ok.and.options%burn_steps>=0.and.options%stride>0.and.options%pilot_samples>0
    ok=ok.and.ieee_is_finite(options%guide_fraction).and.options%guide_fraction>0
    ok=ok.and.all(ieee_is_finite(x)).and.ieee_is_finite(j2).and.ieee_is_finite(j3)
    if(present(metric))ok=ok.and.size(metric,1)==np.and.size(metric,2)==np.and.need_gradient
    if(present(mean_derivative))ok=ok.and.size(mean_derivative)==np.and.need_gradient
    call collective_valid(ok)
    if(.not.ok)then
      info%message='invalid objective options, parameter shape, or requested derivatives';return
    end if
    if(present(state))then
      chain=>state
    else
      chain=>local_state
    end if
    allocate(theta(nfull),full_derivative(nfull),pilot_spin(n),failure_spin(n))
    chart=nfull-np
    if(chart==1)then
      theta(1)=1;theta(2:)=x
    else
      theta=x
    end if
    call unpack_amplitudes(n,theta,a)
    call initialize_square_model(model,options%lx,options%ly,j2,j3)
    call random_seed(size=nrng);allocate(caller_rng(nrng));call random_seed(get=caller_rng)
    ok=.true.
    if(allocated(chain%rng))ok=size(chain%rng)==nrng
    call collective_valid(ok)
    if(.not.ok)then
      info%message='objective RNG state size differs from this compiler';return
    end if
    if(allocated(chain%rng))then
      call random_seed(put=chain%rng)
    else
      allocate(seed_rng(nrng))
      do i=1,nrng
        seed_rng(i)=int(modulo(int(options%seed,i8)+104729_i8*rank+7919_i8*i,2147483646_i8))+1
      end do
      call random_seed(put=seed_rng)
    end if
    rng_active=.true.
    if(allocated(chain%spin))then
      if(size(chain%spin)/=n)deallocate(chain%spin)
    end if
    if(.not.allocated(chain%spin))then
      allocate(chain%spin(n));call uniform_spin(chain%spin)
    else if(any(abs(chain%spin)/=1).or.sum(chain%spin)/=0)then
      call uniform_spin(chain%spin)
    end if

    ! Independent uniform Sz=0 pilot, with a global log-sum-exp normalizer.
    t_phase=MPI_WTIME()
    allocate(pilot_log(options%pilot_samples));pilot_log=-huge(1.0_dp)
    local_max=-huge(1.0_dp);ok=.true.
    call timing_start(stamp_stage)
    do i=1,options%pilot_samples
      call uniform_spin(pilot_spin)
      call evaluate_amplitude(pilot_spin,a,la,phase,condition,ok)
      if(.not.ok)exit
      if(phase/=0)then
        pilot_log(i)=la;local_max=max(local_max,la)
      end if
    end do
    call timing_end(pt_pilot,stamp_stage);call timing_start(stamp_stage)
    call collective_valid(ok)
    if(.not.ok)then
      info%message='uniform pilot amplitude evaluation failed';goto 900
    end if
    call MPI_ALLREDUCE(local_max,global_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,comm,ierr)
    if(global_max==-huge(1.0_dp))then
      info%message='uniform pilot found only exact nodes; increase pilot_samples';goto 900
    end if
    local_sum=0
    do i=1,options%pilot_samples
      if(pilot_log(i)/=-huge(1.0_dp))local_sum=local_sum+exp(2*(pilot_log(i)-global_max))
    end do
    call MPI_ALLREDUCE(local_sum,global_sum,1,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
    log_floor=log(options%guide_fraction)+2*global_max+ &
      log(global_sum/(real(options%pilot_samples,dp)*nproc))
    info%log_floor=log_floor
    call timing_end(pt_pilot_mpi,stamp_stage);call timing_start(stamp_stage)
    info%pilot_seconds=MPI_WTIME()-t_phase;t_phase=MPI_WTIME()
    call evaluate_amplitude(chain%spin,a,la,phase,condition,ok)
    if(ok)then
      logq=guide_logq(la,phase,log_floor)
      call guide_exchange(chain%spin,a,log_floor,la,phase,logq,options%burn_steps,ac,at,ok)
    end if
    call collective_valid(ok)
    if(.not.ok)then
      info%message='full-support chain equilibration failed';goto 900
    end if
    accepted=ac;attempted=at;nodes=0;part_sum=0
    nsq=0
    if(options%measure_spin_structure)nsq=n
    ndiag=nsq
    if(options%measure_marshall_sign)ndiag=ndiag+1
    stripe_index=1+options%lx/2
    neel_index=0
    if(nsq>0.and.mod(options%ly,2)==0)neel_index=stripe_index+options%lx*(options%ly/2)
    nstats=ndiag+nsq
    if(neel_index>0)nstats=nstats+nsq
    if(ndiag>0)then
      allocate(spin_basis(nsq,n),checkerboard_a(n),diag_blocks(ndiag,options%blocks),diag_values(nstats), &
        diag_mean(ndiag),diag_sum(nstats),diag_square(nstats),diag_chain(nstats),diag_chain2(nstats),diag_stderr(nstats))
      do site=1,n
        checkerboard_a(site)=mod(mod(site-1,options%lx)+(site-1)/options%lx,2)==0
        do kq=1,nsq
          angle=2*acos(-1.0_dp)*(real(mod(kq-1,options%lx)*mod(site-1,options%lx),dp)/options%lx+ &
            real(((kq-1)/options%lx)*((site-1)/options%lx),dp)/options%ly)
          spin_basis(kq,site)=cmplx(cos(angle),sin(angle),dp)
        end do
      end do
      diag_blocks=0
    end if
    call timing_end(pt_warmup,stamp_stage)
    allocate(values(ns),weights(ns),hvalues(ns),residual(ns),mu(np),cross(np))
    if(need_gradient)allocate(dvalues(np,ns))
    if(present(bank))then
      nbank=min(ns,options%bank_samples_per_rank)
      if(nbank>0)then
        bank%lx=options%lx;bank%ly=options%ly;bank%j2=j2;bank%j3=j3
        bank%nparameters=np;bank%nsamples=nbank;bank%log_floor=log_floor
        bank%xref=x
        allocate(bank%spin(n,nbank),bank%sample_index(nbank),bank%logq(nbank), &
          bank%base_weight(nbank),bank%base_numerator(nbank))
        do i=1,nbank
          bank%sample_index(i)=1+(i-1)*(ns-1)/(nbank-1)
        end do
      end if
    end if
    do k=1,ns
      call timing_start(stamp_stage)
      call guide_exchange(chain%spin,a,log_floor,la,phase,logq,options%stride,ac,at,ok,failure_spin)
      call timing_end(pt_moves,stamp_stage)
      if(.not.ok)then
        failure_stage="proposal permanent";exit
      end if
      accepted=accepted+ac;attempted=attempted+at
      call timing_start(stamp_stage)
      call weighted_raw_observables(model,a,chain%spin,logq,v,full_derivative,hparts,ok, &
        need_gradient=need_gradient,failure_stage=failure_stage)
      call timing_end(pt_observables,stamp_stage)
      if(.not.ok)then
        failure_spin=chain%spin;exit
      end if
      call timing_start(stamp_stage)
      values(k)=v;weights(k)=v*v;hvalues(k)=sum(hparts);part_sum=part_sum+v*hparts
      if(ndiag>0)then
        call configuration_spin_sign(chain%spin,v,spin_basis,checkerboard_a,diag_values(:nsq),raw_marshall)
        if(options%measure_marshall_sign)diag_values(ndiag)=raw_marshall
        block_index=1+(k-1)/(ns/options%blocks)
        diag_blocks(:,block_index)=diag_blocks(:,block_index)+weights(k)*diag_values(:ndiag)
      end if
      if(present(bank))then
        if(jbank<=nbank)then
          if(k==bank%sample_index(jbank))then
            bank%spin(:,jbank)=chain%spin;bank%logq(jbank)=logq
            bank%base_weight(jbank)=weights(k);bank%base_numerator(jbank)=v*hvalues(k)
            jbank=jbank+1
          end if
        end if
      end if
      if(need_gradient)dvalues(:,k)=full_derivative(1+chart:)
      if(phase==0)nodes=nodes+1_i8
      call timing_end(pt_misc,stamp_stage);call timing_start(stamp_stage)
      ! Progress earlier collectives while other ranks remain in MPI.
      call MPI_IPROBE(MPI_ANY_SOURCE,MPI_ANY_TAG,comm, &
        mpi_message_pending,mpi_probe_status,ierr)
      call timing_end(pt_progress,stamp_stage)
    end do
    if(.not.ok)then
      write(*,'(a,i0,a,i0,2a)')'FAIL_SAMPLE rank=',rank,' sample=',k,' stage=',trim(failure_stage)
      write(*,'(a,2(es25.16,1x))')'FAIL_LOGQ_FLOOR ',logq,log_floor
      write(*,'(a,*(i0,1x))')'FAIL_SPIN ',failure_spin
    end if
    call timing_start(stamp_stage)
    call collective_valid(ok)
    call timing_end(pt_wait,stamp_stage)
    if(.not.ok)then
      info%message='full-support weighted observable evaluation failed';goto 900
    end if
    info%sampling_seconds=MPI_WTIME()-t_phase;t_phase=MPI_WTIME()
    call timing_start(stamp_stage)
    totals=[sum(weights),sum(weights**2),part_sum]
    call MPI_ALLREDUCE(totals,global_totals,5,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
    nt=real(ns,dp)*nproc;mean_w=global_totals(1)/nt;mean_w2=global_totals(2)/nt
    ok=all(ieee_is_finite(global_totals)).and.mean_w>tiny(1.0_dp)
    if(.not.ok)then
      info%message='zero or nonfinite sampled wavefunction norm';goto 900
    end if
    info%mean_weight=mean_w;info%energy_parts=global_totals(3:5)/global_totals(1)
    energy=sum(info%energy_parts)
    mu=0;cross=0
    if(need_gradient)then
      mu=matmul(dvalues,values);cross=matmul(dvalues,hvalues)
      call MPI_ALLREDUCE(MPI_IN_PLACE,mu,np,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,cross,np,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      mu=mu/global_totals(1);gradient=2*(cross/global_totals(1)-energy*mu)
      if(present(mean_derivative))mean_derivative=mu
      if(present(metric))then
        allocate(gram(np,np));gram=matmul(dvalues,transpose(dvalues))
        call MPI_ALLREDUCE(MPI_IN_PLACE,gram,np*np,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
        metric=gram/global_totals(1)
        do i=1,np
          metric(:,i)=metric(:,i)-mu*mu(i)
        end do
        metric=0.5_dp*(metric+transpose(metric))
      end if
    else
      info%gradient_stderr=0
    end if

    ! Delta-method influence residual for the self-normalized E=A/B.
    ! Chain-to-chain dispersion is an independent conservative comparison.
    residual=(values*hvalues-energy*weights)/mean_w
    em=sum(residual)/ns;var=sum((residual-em)**2)/real(ns-1,dp)
    tau=statistical_inefficiency(residual)
    allocate(chain_means(nproc),chain_vars(nproc),chain_taus(nproc))
    call MPI_ALLGATHER(em,1,MPI_DOUBLE_PRECISION,chain_means,1,MPI_DOUBLE_PRECISION,comm,ierr)
    call MPI_ALLGATHER(var,1,MPI_DOUBLE_PRECISION,chain_vars,1,MPI_DOUBLE_PRECISION,comm,ierr)
    call MPI_ALLGATHER(tau,1,MPI_DOUBLE_PRECISION,chain_taus,1,MPI_DOUBLE_PRECISION,comm,ierr)
    mean_tau=sum(chain_taus)/nproc;info%autocorrelation_time=mean_tau
    se_within=sqrt(sum(chain_vars*chain_taus/ns))/nproc;se_between=0
    if(nproc>1)se_between=sqrt(sum((chain_means-sum(chain_means)/nproc)**2)/(real(nproc,dp)*(nproc-1)))
    info%energy_stderr=max(se_within,se_between)
    info%effective_samples=nt*mean_w**2/mean_w2/max(1.0_dp,mean_tau)
    if(need_gradient)then
      ! Influence of G=2(C/B-E*D/B), including numerator/denominator covariance.
      ! Block means keep within-chain correlations; compare with whole chains.
      allocate(gblock(np),gsum(np),gsq(np),gchain(np),gc2(np))
      gsum=0;gsq=0;gchain=0;bs=ns/options%blocks
      do ib=1,options%blocks
        lo=(ib-1)*bs+1;hi=ib*bs;gblock=0
        do k=lo,hi
          gblock=gblock+2*((dvalues(:,k)-mu*values(k))*(hvalues(k)-energy*values(k))- &
            0.5_dp*gradient*weights(k))/mean_w
        end do
        gblock=gblock/bs;gsum=gsum+gblock;gsq=gsq+gblock**2;gchain=gchain+gblock/options%blocks
      end do
      gc2=gchain**2
      call MPI_ALLREDUCE(MPI_IN_PLACE,gsum,np,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,gsq,np,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,gchain,np,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,gc2,np,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      nb=real(options%blocks,dp)*nproc
      info%gradient_stderr=sqrt(max(0.0_dp,gsq-gsum**2/nb)/(nb*(nb-1)))
      info%gradient_stderr=info%gradient_stderr*sqrt(max(1.0_dp,maxval(chain_taus)/bs))
      if(nproc>1)info%gradient_stderr=max(info%gradient_stderr, &
        sqrt(max(0.0_dp,gc2-gchain**2/nproc)/(real(nproc,dp)*(nproc-1))))
    end if
    if(ndiag>0)then
      ! Diagonal observables under the frozen guide: <w O>_Q/<w>_Q.
      ! Block influence residuals include denominator fluctuations and keep
      ! within-chain correlations; compare to whole-chain dispersion.
      diag_mean=sum(diag_blocks,dim=2)
      call MPI_ALLREDUCE(MPI_IN_PLACE,diag_mean,ndiag,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      diag_mean=diag_mean/global_totals(1)
      bs=ns/options%blocks;diag_sum=0;diag_square=0;diag_chain=0
      do ib=1,options%blocks
        lo=(ib-1)*bs+1;hi=ib*bs
        diag_values(:ndiag)=(diag_blocks(:,ib)-diag_mean*sum(weights(lo:hi)))/(real(bs,dp)*mean_w)
        if(nsq>0)diag_values(ndiag+1:ndiag+nsq)=diag_values(:nsq)-diag_values(stripe_index)
        if(neel_index>0)diag_values(ndiag+nsq+1:)=diag_values(:nsq)-diag_values(neel_index)
        diag_sum=diag_sum+diag_values;diag_square=diag_square+diag_values**2
        diag_chain=diag_chain+diag_values/options%blocks
      end do
      diag_chain2=diag_chain**2
      call MPI_ALLREDUCE(MPI_IN_PLACE,diag_sum,nstats,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,diag_square,nstats,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,diag_chain,nstats,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,diag_chain2,nstats,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
      nb=real(options%blocks,dp)*nproc
      diag_stderr=sqrt(max(0.0_dp,diag_square-diag_sum**2/nb)/(nb*(nb-1)))
      if(nproc>1)diag_stderr=max(diag_stderr, &
        sqrt(max(0.0_dp,diag_chain2-diag_chain**2/nproc)/(real(nproc,dp)*(nproc-1))))
      if(options%measure_spin_structure)then
        info%spin_structure_all=diag_mean(:nsq);info%spin_structure_all_stderr=diag_stderr(:nsq)
        info%spin_difference_from_stripe_stderr=diag_stderr(ndiag+1:ndiag+nsq)
        if(neel_index>0)info%spin_difference_from_neel_stderr=diag_stderr(ndiag+nsq+1:)
        info%spin_structure=diag_mean(stripe_index:nsq:options%lx)
        info%spin_structure_stderr=diag_stderr(stripe_index:nsq:options%lx)
        info%spin_structure_measured=.true.
      end if
      if(options%measure_marshall_sign)then
        info%marshall_mean=diag_mean(ndiag);info%marshall_stderr=diag_stderr(ndiag)
        info%marshall_sign_measured=.true.
      end if
    end if
    counts=[int(accepted,i8),int(attempted,i8)]
    call MPI_ALLREDUCE(counts,global_counts,2,MPI_INTEGER8,MPI_SUM,comm,ierr)
    call MPI_ALLREDUCE(nodes,total_nodes,1,MPI_INTEGER8,MPI_SUM,comm,ierr)
    info%acceptance=real(global_counts(1),dp)/max(1.0_dp,real(global_counts(2),dp))
    info%node_samples=total_nodes;info%number_samples=int(ns,i8)*nproc
    info%statistics_seconds=MPI_WTIME()-t_phase
    timings=[info%pilot_seconds,info%sampling_seconds,info%statistics_seconds,MPI_WTIME()-t_start]
    call MPI_ALLREDUCE(MPI_IN_PLACE,timings,4,MPI_DOUBLE_PRECISION,MPI_MAX,comm,ierr)
    info%pilot_seconds=timings(1);info%sampling_seconds=timings(2)
    info%statistics_seconds=timings(3);info%total_seconds=timings(4)
    ok=ieee_is_finite(energy).and.all(ieee_is_finite(gradient)).and.ieee_is_finite(info%energy_stderr)
    if(present(metric))ok=ok.and.all(ieee_is_finite(metric))
    call collective_valid(ok)
    call timing_end(pt_statistics,stamp_stage)
    info%ok=ok;info%gradient_computed=need_gradient.and.ok
    if(present(bank))bank%ready=ok.and.nbank>=2.and.jbank==nbank+1
    if(ok)then
      info%message='full-support importance objective evaluated'
    else
      info%message='nonfinite full-support objective statistics'
    end if
900 continue
    if(rng_active)then
      if(.not.allocated(chain%rng))allocate(chain%rng(nrng))
      call random_seed(get=chain%rng);call random_seed(put=caller_rng)
      chain%calls=chain%calls+1
    end if
    call timing_end(pt_total,stamp_total)
    call timing_flush(comm,ns,need_gradient)
  contains
    subroutine collective_valid(valid)
      logical,intent(inout) :: valid
      local_flag=merge(1,0,valid)
      call MPI_ALLREDUCE(local_flag,global_flag,1,MPI_INTEGER,MPI_MIN,comm,ierr)
      valid=global_flag==1
    end subroutine
  end subroutine evaluate_objective

  pure subroutine configuration_spin_sign(spin,signed_amplitude,basis,checkerboard_a,sq,marshall)
    ! Spin singlet: S(q)=3/(4N) |sum_i spin_i exp(i q.r_i)|^2,
    ! with spin_i=+/-1. Marshall is relative to (-1)^N_down,A.
    ! The caller applies the |psi|^2/Q importance weight. Exact nodes carry
    ! zero weight, so defining their sign as zero discards no physical mass.
    integer,intent(in)::spin(:)
    real(dp),intent(in)::signed_amplitude
    complex(dp),intent(in)::basis(:,:)
    logical,intent(in)::checkerboard_a(:)
    real(dp),intent(out)::sq(:),marshall
    sq=.75_dp*abs(matmul(basis,real(spin,dp)))**2/size(spin)
    marshall=0
    if(signed_amplitude/=0)then
      marshall=sign(1.0_dp,signed_amplitude)
      if(mod(count(checkerboard_a.and.spin==-1),2)==1)marshall=-marshall
    end if
  end subroutine configuration_spin_sign

  subroutine uniform_spin(spin)
    integer,intent(out) :: spin(:)
    integer :: k,j,tmp
    real(dp) :: u
    spin=-1;spin(:size(spin)/2)=1
    do k=size(spin),2,-1
      call random_number(u);j=1+int(u*k)
      tmp=spin(j);spin(j)=spin(k);spin(k)=tmp
    end do
  end subroutine

  pure real(dp) function guide_logq(logabs,phase,log_floor) result(logq)
    real(dp),intent(in) :: logabs,phase,log_floor
    real(dp) :: hi,lo
    logq=log_floor
    if(phase==0)return
    hi=max(2*logabs,log_floor);lo=min(2*logabs,log_floor)
    logq=hi+log(1+exp(lo-hi))
  end function

  subroutine guide_exchange(spin,a,log_floor,logabs,phase,logq,nsteps,accepted,attempted,ok,failure_spin)
    integer,intent(inout) :: spin(:)
    real(dp),intent(in) :: a(:,:),log_floor
    real(dp),intent(inout) :: logabs,phase,logq
    integer,intent(in) :: nsteps
    integer,intent(out) :: accepted,attempted
    integer,optional,intent(out)::failure_spin(:)
    logical,intent(out) :: ok
    integer :: i,j,k,n,trial(size(spin)),up(size(spin)/2),dn(size(spin)/2)
    real(dp) :: u,v,lt,pt,qt,condition
    n=size(spin)/2;accepted=0;attempted=0;ok=.true.
    do k=1,nsteps
      up=pack([(i,i=1,size(spin))],spin==1);dn=pack([(i,i=1,size(spin))],spin==-1)
      call random_number(u);call random_number(v)
      i=up(1+int(n*u));j=dn(1+int(n*v));trial=spin;trial(i)=-trial(i);trial(j)=-trial(j)
      call evaluate_amplitude(trial,a,lt,pt,condition,ok)
      if(.not.ok)then
        if(present(failure_spin))failure_spin=trial
        return
      end if
      qt=guide_logq(lt,pt,log_floor);attempted=attempted+1
      call random_number(u)
      if(log(max(tiny(1.0_dp),u))<min(0.0_dp,qt-logq))then
        spin=trial;logabs=lt;phase=pt;logq=qt;accepted=accepted+1
      end if
    end do
  end subroutine
end module rvb_objective
