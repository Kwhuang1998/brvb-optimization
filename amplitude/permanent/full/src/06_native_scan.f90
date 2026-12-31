program native_rvb_scan
  use mpi
  use iso_fortran_env,only:compiler_version
  use ieee_arithmetic,only:ieee_is_finite
  use bvmc_precision,only:dp
  use bvmc_model_mod,only:square_model_t,initialize_square_model
  use rvb_amplitude,only:make_indices,unpack_amplitudes,evaluate_amplitude,block_factorization
  use rvb_sampling,only:initialize_chain,exchange_steps,statistical_inefficiency
  use rvb_observables,only:local_energy
  use rvb_full_support,only:use_batched_exchange,allow_exchange_fallback
  use rvb_sr,only:sr_direction
  use rvb_lbfgs,only:lbfgs_state_t,lbfgs_init,lbfgs_propose,lbfgs_reset,lbfgs_write,lbfgs_read
  use rvb_sample_policy,only:next_sample_count
  use rvb_objective,only:evaluate_objective=>evaluate,objective_options_t,objective_info_t,objective_state_t,objective_bank_t
  use rvb_candidates,only:evaluate_candidates,candidate_result_t
  use rvb_step_policy,only:make_step_candidates,select_step
  use rvb_sd,only:sd_state_t,sd_init,sd_reset,sd_propose,sd_write,sd_read,angle_update_rate
  use rvb_stop_policy,only:gradient_energy_pair_stop,gradient_relay_decision
  use rvb_amplitude_sign,only:write_amplitude_sign
  use rvb_timing,only:timing_configure,timing_set_epoch
  use native_io
  implicit none
  integer,parameter::max_points=64,history_size=10
  integer::first_window=5,continuation_window=5,window_size=5,lbfgs_memory=10
  logical::energy_span_only=.false.,pair_accepted=.false.,used_fallback=.false.,clipped=.false.
  logical::gradient_stop_only=.false.,single_stop_mode=.false.
  logical::gradient_energy_stop=.false.
  logical::continuous_gradient_relay=.false.
  logical::gradient_relay_scan=.false.,relay_promote=.false.,relay_capped=.false.,point_measured=.false.
  real(dp)::relay_gradient_tol=2e-4_dp
  real(dp)::gradient_excess=0,energy_change=-1,energy_change_limit=0,inherited_stop_span=-1
  integer::inherited_stop_window=0
  real(dp)::gradient_tol=1e-4_dp,gradient_max_abs=0
  logical::compact_output=.false.,adaptive_samples=.false.,full_support=.false.
  logical::force_initial_measurement=.false.
  logical::measure_spin_structure=.false.,measure_marshall_sign=.false.,measure_amplitude_sign=.false.
  integer::pilot_samples=32,stripe_stop_mode=0
  real(dp)::guide_fraction=.05_dp
  logical::line_search=.false.,previous_step_accepted=.false.,last_trial_accepted=.false.,stalled_window=.false.
  integer::move_hist(history_size)=0
  integer::probe_samples=32
  real(dp)::probe_z=1.0_dp,probe_min_ess=.5_dp,probe_eta_min=.01875_dp,probe_eta_max=.9_dp,probe_radius=0
  type(objective_bank_t)::step_bank
  character(8)::optimizer='SR'
  type(lbfgs_state_t)::lbfgs
  type(sd_state_t)::sd
  real(dp)::sd_accel=.2_dp,sd_eta_min=.01_dp,sd_eta_max=10._dp,sd_cosine=0,sd_clip_scale=1
  integer::lx=6,ly=6,npoints=1,base_samples=64,max_samples=2048,measure_samples=512
  integer::burn_steps=360,stride=18,blocks=4,min_epochs=12,max_epochs=1200,seed=20261027
  integer::measure_min_samples=2048,measured_samples=0
  integer::stop_after_updates=0,initial_min_epochs=12,fine_min_epochs=8,fine_start_samples=256
  integer::precision_level=0,refinement_epoch=0,last_epoch_samples=0
  real(dp)::j2_values(max_points)=0,eta=0.3_dp,cutoff=1e-5_dp,regularizer=.01_dp,max_step=.02_dp
  real(dp)::j3_values(max_points)=0
  real(dp)::energy_tol=1e-3_dp,error_tol=5e-4_dp,gradient_noise_factor=3,min_ess=256
  real(dp)::wall_seconds=169200,reserve_seconds=600
  real(dp)::fine_energy_tol=1e-5_dp,fine_error_tol=1e-5_dp,measurement_error_tol=1e-5_dp
  real(dp)::competition_tol=1e-4_dp,fine_eta=.05_dp,fine_max_step=.005_dp
  real(dp)::baseline_E(max_points)=huge(1.0_dp),baseline_SE(max_points)=0
  real(dp)::active_energy_tol,active_error_tol,projected_cost,projected_measure_samples,last_epoch_cost=0
  logical::enable_refinement=.false.,do_refine
  character(1024)::amplitude_file='',output_dir='results/native',input_file,point_dir,filename,oldfile
  character(1)::space='C'
  logical::resume=.true.
  namelist /scan/measure_min_samples,space,lx,ly,npoints,j2_values,j3_values,base_samples,max_samples,measure_samples,burn_steps,stride,blocks, &
    min_epochs,max_epochs,seed,eta,cutoff,regularizer,max_step,energy_tol,error_tol,gradient_noise_factor,min_ess, &
    wall_seconds,reserve_seconds,amplitude_file,output_dir,resume,stop_after_updates, &
    initial_min_epochs,fine_min_epochs,fine_start_samples,fine_energy_tol,fine_error_tol,measurement_error_tol, &
    competition_tol,fine_eta,fine_max_step,baseline_E,baseline_SE,enable_refinement, &
    optimizer,lbfgs_memory,first_window,continuation_window,energy_span_only,compact_output,adaptive_samples,full_support,pilot_samples,guide_fraction, &
    line_search,probe_samples,probe_z,probe_min_ess,probe_eta_min,probe_eta_max,probe_radius, &
    sd_accel,sd_eta_min,sd_eta_max,force_initial_measurement,gradient_stop_only,gradient_tol,gradient_energy_stop, &
    measure_spin_structure,measure_marshall_sign,measure_amplitude_sign,stripe_stop_mode,continuous_gradient_relay, &
    gradient_relay_scan,relay_gradient_tol
  type(square_model_t)::model
  type(objective_info_t)::final_physical_info
  integer::rank,nproc,ierr,n,m,np,ip=1,epoch=1,ns,nh=0,phase=0,generation=0,slot=0
  integer::next_ns,i,j,k,b,u,ios,ia,it,accepted,attempted,nret,updates=0,completed_points=0
  integer,allocatable::pi(:),pj(:),ix(:),spin(:),rng(:)
  logical,allocatable::ab(:),all_active(:)
  real(dp),allocatable::theta(:),a(:,:),score(:),o(:,:),e(:),parts(:,:),mu(:),cov(:,:),g(:),gse(:),delta(:),eig(:)
  real(dp),allocatable::chainmean(:),chainvar(:),taus(:)
  real(dp)::hist(history_size)=0,last_e=0,last_se=0,last_ess=0,gnorm=0,gnoise=0,stepnorm=0
  real(dp)::solve_cpu_start,solve_cpu_end
  real(dp)::logamp,signamp,condition,t0,t_epoch,t_sample,t_solve,dt,mean_e,se_e,ess,sr_clip_scale=1
  real(dp)::e_final,se_final,part_final(3),ess_final,energy_span,noise_floor,used_eta,used_step
  logical::ok,exists,candidate,passed,finished=.false.,stopped=.false.,budget_stop=.false.
  character(64)::state='initializing',point_label
  call MPI_INIT(ierr);call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr);call MPI_COMM_SIZE(MPI_COMM_WORLD,nproc,ierr)
  t0=MPI_WTIME();call get_command_argument(1,input_file)
  open(newunit=u,file=trim(input_file),status='old',iostat=ios);call require(ios==0,'cannot open scan input')
  read(u,nml=scan,iostat=ios);close(u);call require(ios==0,'invalid scan namelist')
  call timing_configure()
  single_stop_mode=energy_span_only.or.gradient_stop_only.or.gradient_energy_stop.or.continuous_gradient_relay.or.gradient_relay_scan
  if(continuous_gradient_relay)call require(optimizer=='LBFGS'.and.full_support.and.npoints==1.and. &
    .not.energy_span_only.and..not.gradient_stop_only.and..not.gradient_energy_stop.and. &
    .not.adaptive_samples.and..not.line_search.and..not.force_initial_measurement.and. &
    (max_samples==base_samples.or.max_samples==2*base_samples).and.gradient_tol>0, &
    'continuous L-BFGS fixed or two-stage sampling settings')
  if(gradient_relay_scan)call require(optimizer=='LBFGS'.and.full_support.and. &
    .not.continuous_gradient_relay.and..not.energy_span_only.and..not.gradient_stop_only.and. &
    .not.gradient_energy_stop.and..not.adaptive_samples.and..not.line_search.and. &
    .not.enable_refinement.and.max_samples==2*base_samples.and.max_epochs>=0.and. &
    relay_gradient_tol>=gradient_tol.and.gradient_tol>0,'gradient relay settings')
  if(gradient_energy_stop)call require(.not.energy_span_only.and..not.gradient_stop_only.and. &
    .not.adaptive_samples.and..not.line_search.and.first_window==2.and.continuation_window==2.and. &
    gradient_tol>0,'gradient-energy stopping requires two energies, fixed samples and a positive gradient threshold')
  if(gradient_stop_only)call require((.not.adaptive_samples.or.energy_span_only).and. &
    .not.line_search.and.gradient_tol>0, &
    'raw gradient stopping requires fixed samples or energy-window adaptive sampling')
  call require(space=='B'.or.space=='C','space must be B or C')
  call require(abs(stripe_stop_mode)<=1,'stripe_stop_mode must be -1, 0 or 1')
  if(stripe_stop_mode/=0)call require(measure_spin_structure.and.full_support,'stripe stop requires measured full spin structure')
  call require(optimizer=='SR'.or.optimizer=='LBFGS'.or.optimizer=='SD'.or.optimizer=='SRANGLE','unknown optimizer')
  if(optimizer=='SD'.or.optimizer=='SRANGLE')then
    call require(full_support.and.single_stop_mode.and..not.line_search,'angle-rate optimizer requires full-support single-criterion mode without line search')
    call require(sd_accel>0.and.sd_accel<1.and.sd_eta_min>0.and.sd_eta_max>=eta.and.eta>=sd_eta_min,'SD learning rate settings')
  end if
  call require(min(first_window,continuation_window)>=2.and. &
    max(first_window,continuation_window)<=history_size,'energy window sizes')
  if(single_stop_mode)then
    call require(.not.enable_refinement,'energy-span-only scan has no hidden fine-stage gate')
    if(.not.adaptive_samples.and..not.continuous_gradient_relay.and..not.gradient_relay_scan) &
      call require(base_samples==max_samples,'energy-span-only fixed samples')
  end if
  call require(.not.adaptive_samples.or.energy_span_only,'adaptive sampling requires energy-span-only mode')
  if(line_search)then
    call require(optimizer=='SR'.and.full_support.and.energy_span_only,'line search requires full-support SR energy-window mode')
    call require(probe_samples>=2.and.probe_z>=0.and.probe_min_ess>=0.and.probe_min_ess<=1,'line-search sample/confidence settings')
    call require(probe_eta_min>0.and.probe_eta_max>=eta.and.eta>=probe_eta_min,'line-search learning rate range')
  end if
  call require(npoints>0.and.npoints<=max_points.and.lx*ly<=36.and.mod(lx*ly,2)==0,'lattice/grid')
  if(any(j3_values(:npoints)/=0))call require(full_support,'nonzero J3 requires the full-support objective')
  if(measure_spin_structure.or.measure_marshall_sign)call require(full_support,'online diagnostics require the full-support objective')
  call require(base_samples>=8.and.max_samples>=base_samples.and.blocks>=2,'sample counts')
  call require(mod(base_samples,blocks)==0.and.mod(max_samples,blocks)==0.and.mod(measure_samples,blocks)==0, &
    'sample counts must be divisible by blocks')
  call require(energy_tol>0.and.error_tol>0.and.max_epochs>=min_epochs.and.measure_samples>=8,'stopping settings')
  call require(fine_start_samples<=max_samples.or..not.enable_refinement,'fine sampling exceeds maximum')
  call require(measurement_error_tol>0,'measurement error tolerance')
  call require((wall_seconds==0.or.wall_seconds>reserve_seconds).and.stride>0.and.burn_steps>=0,'time/chain settings')
  use_batched_exchange=.true.;allow_exchange_fallback=.false.
  block_factorization=.true.;ns=base_samples;used_eta=eta;used_step=max_step
  if(rank==0)then
    open(newunit=u,file=trim(output_dir)//'/input_used.nml',status='replace');write(u,nml=scan);close(u)
    open(newunit=u,file=trim(output_dir)//'/compiler.txt',status='replace');write(u,'(a)')compiler_version();close(u)
    write(*,'(a,i0,a)')'NATIVE_SCAN MPI initialized once; ranks=',nproc,' space='//space//', reference a(0,ex)=1'
    if(full_support)write(*,'(a)')'ELOC_MODE=batch_only_real64; roundoff_gate=off; per_bond_fallback=off'
  end if
  call MPI_BARRIER(MPI_COMM_WORLD,ierr)
  call initialize_square_model(model,lx,ly,j2_values(1),j3_values(1));n=model%nsite
  call make_indices(n,pi,pj);m=size(pi);allocate(theta(m),score(m),spin(n),ab(m))
  ab=modulo(model%x(pi)+model%y(pi)+model%x(pj)+model%y(pj),2)==1
  np=m-1
  if(space=='B')np=count(ab)-1
  allocate(ix(np),all_active(np));k=0
  do i=2,m
    if(ab(i).or.space=='C')then
      k=k+1;ix(k)=i
    end if
  end do
  call require(k==np.and.ab(1),'reference must be an AB bond');all_active=.true.
  allocate(o(np,max_samples),e(max_samples),parts(2,max_samples),mu(np),cov(np,np),g(np),gse(np), &
    delta(np),eig(np),chainmean(nproc),chainvar(nproc),taus(nproc))
  call lbfgs_init(lbfgs,all_active,ok,memory=lbfgs_memory);call require(ok,'L-BFGS initialization')
  call sd_init(sd,all_active,eta,ok);call require(ok,'SD initialization')
  open(newunit=u,file=trim(amplitude_file),status='old',iostat=ios);call require(ios==0,'missing seed amplitude')
  read(u,*)i;call require(i==n,'seed site count');read(u,*)theta;close(u)
  if(space=='B')then
    where(.not.ab)theta=0
  end if
  call require(all(ieee_is_finite(theta)).and.abs(theta(1))>1e-12_dp*sqrt(sum(theta**2)),'invalid reference amplitude')
  theta=theta/theta(1);theta(1)=1;spin=0
  if(resume)call restore_checkpoint()
  if(force_initial_measurement.and.generation==0)phase=1
  if(ip>npoints)finished=.true.
  scan_points: do while(.not.finished.and..not.stopped)
    window_size=continuation_window
    if(ip==1)window_size=first_window
    call initialize_square_model(model,lx,ly,j2_values(ip),j3_values(ip))
    write(point_label,'("point_",i3.3,"_J2_",f8.6,"_J3_",f8.6)')ip,j2_values(ip),j3_values(ip)
    point_dir=trim(output_dir)//'/'//trim(point_label)
    if(rank==0)then
      open(newunit=u,file=trim(point_dir)//'/parameters.csv',status='replace');write(u,'(a)')'index,site_i,site_j'
      do i=1,np
        write(u,'(3(i0,:,","))')ix(i),pi(ix(i)),pj(ix(i))
      end do
      close(u)
      inquire(file=trim(point_dir)//'/epochs.csv',exist=exists)
      open(newunit=u,file=trim(point_dir)//'/epochs.csv',position='append')
      if(.not.exists)then
        if(compact_output.and.gradient_energy_stop)then
          write(u,'(a)')'epoch,samples_per_chain,E_site,stderr,energy_span,window_count,elapsed_s,gradient_energy_candidate'
        else if(compact_output.and.gradient_stop_only.and.energy_span_only)then
          write(u,'(a)')'epoch,samples_per_chain,E_site,stderr,energy_span,window_count,elapsed_s,window_gradient_candidate'
        else if(compact_output.and.gradient_stop_only)then
          write(u,'(a)')'epoch,samples_per_chain,E_site,stderr,energy_span,window_count,elapsed_s,gradient_candidate'
        else if(compact_output)then
          write(u,'(a)')'epoch,samples_per_chain,E_site,stderr,energy_span,window_count,elapsed_s,plateau_candidate'
        else
          write(u,'(a)')'epoch,samples_per_chain,E_site,stderr,ESS,gradient_norm,gradient_noise_norm,'// &
            'step_norm,retained_modes,acceptance,sampling_s,solve_s,elapsed_s,plateau_candidate'
        end if
      end if
      close(u)
      write(*,'(a,i0,2(a,f8.6),a,i0,a,i0)')'POINT ',ip,' J2=',j2_values(ip),' J3=',j3_values(ip),' epoch=',epoch,' samples=',ns
    end if
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call update_matrix()
    if(generation==0.or.(epoch==1.and.phase==0))then
      call initialize_chain(spin,a,seed+(ip-1)*100003+rank*104729,logamp,signamp,ok)
      call require(ok,'chain initialization')
    else
      call evaluate_amplitude(spin,a,logamp,signamp,condition,ok);call require(ok,'restored amplitude')
    end if
    passed=.false.;point_measured=.false.;state='optimizing';call write_status()
    optimize_point: do
      dt=MPI_WTIME()-t0
      call MPI_ALLREDUCE(MPI_IN_PLACE,dt,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
      projected_cost=.4_dp*2.0_dp**(n/2-18)*ns+2.0_dp
      if(last_epoch_samples>0)projected_cost=1.5_dp*last_epoch_cost*real(ns,dp)/last_epoch_samples
      if(phase==1.or.phase==2)then
        projected_cost=.4_dp*2.0_dp**(n/2-18)*measure_samples+2.0_dp
        if(last_epoch_samples>0)then
          projected_measure_samples=min(real(measure_samples,dp),max(real(measure_min_samples,dp), &
            real(last_epoch_samples,dp)*2*(last_se/measurement_error_tol)**2))
          projected_cost=1.5_dp*last_epoch_cost*projected_measure_samples/last_epoch_samples
        end if
      end if
      if(wall_seconds>0.and.dt>=wall_seconds-max(reserve_seconds,projected_cost))then
        call save_checkpoint();state='time_checkpoint';budget_stop=.true.;stopped=.true.;exit
      end if
      active_energy_tol=energy_tol;active_error_tol=error_tol
      if(precision_level==1)then
        active_energy_tol=fine_energy_tol;active_error_tol=fine_error_tol
      end if
      if(phase==1.or.phase==2)then
        state='independent_measurement';call write_status()
        call independent_measurement()
        point_measured=.true.
        if(single_stop_mode)then
          passed=phase==1
        else
          passed=phase==1.and.se_final<=measurement_error_tol.and.ess_final>=min_ess.and. &
            abs(e_final-last_e)<=max(active_energy_tol,3*sqrt(se_final**2+last_se**2))
        end if
        if(.not.single_stop_mode.and.passed.and.abs(baseline_E(ip))<1e10_dp)then
          if(e_final>baseline_E(ip)+max(competition_tol,3*sqrt(se_final**2+baseline_SE(ip)**2)))then
            passed=.false.;call write_measurement(passed);call save_checkpoint()
            state='C_above_saved_B';stopped=.true.;exit
          end if
        end if
        if(force_initial_measurement.and.ip==1)then
          call write_measurement(.false.)
        else
          call write_measurement(passed)
        end if
        if(passed.or.gradient_relay_scan)exit
        if(phase==2)then
          phase=0;call save_checkpoint();state='needs_more_optimization';stopped=.true.;exit
        end if
        if(.not.single_stop_mode.and.(se_final>measurement_error_tol.or.ess_final<min_ess))then
          call save_checkpoint();state='needs_more_measurement';stopped=.true.;exit
        end if
        ! A failed independent validation increases statistics without
        ! launching new MPI processes or silently declaring convergence.
        phase=0;ns=min(max_samples,2*ns);nh=0;used_eta=max(.02_dp,used_eta*.7_dp)
        call save_checkpoint()
      end if
      if(epoch>max_epochs.and..not.continuous_gradient_relay.and.(.not.gradient_relay_scan.or.max_epochs>0))then
        phase=2;call save_checkpoint();cycle
      end if
      t_epoch=MPI_WTIME();accepted=0;attempted=0
      if(full_support)then
        call sample_modular_objective(.false.)
        t_sample=MPI_WTIME()-t_epoch
      else
        call evaluate_amplitude(spin,a,logamp,signamp,condition,ok);call require(ok,'current amplitude')
        if(signamp==0)then
          spin=0;call initialize_chain(spin,a,seed+epoch+rank*104729,logamp,signamp,ok)
          call require(ok,'updated state support')
        end if
        call exchange_steps(spin,a,logamp,signamp,burn_steps,ia,it,ok);call require(ok,'equilibration')
        accepted=accepted+ia;attempted=attempted+it
        do k=1,ns
          call exchange_steps(spin,a,logamp,signamp,stride,ia,it,ok);call require(ok,'sampling')
          accepted=accepted+ia;attempted=attempted+it
          call evaluate_amplitude(spin,a,logamp,signamp,condition,ok,score=score)
          call require(ok.and.signamp/=0,'log derivatives')
          o(:,k)=score(ix)
          call local_energy(model,a,spin,logamp,signamp,parts(:,k),ok);call require(ok,'local energy')
          e(k)=sum(parts(:,k))
        end do
        t_sample=MPI_WTIME()-t_epoch;call statistics()
      end if
      if(precision_level==1)refinement_epoch=refinement_epoch+1
      call cpu_time(solve_cpu_start)
      t_solve=MPI_WTIME();sr_clip_scale=1
      if(optimizer=='SRANGLE')then
        ! Only the scalar learning rate uses the raw-gradient angle. The
        ! direction below is obtained by the regularized SR metric solve.
        call angle_update_rate(sd,g,sd_accel,sd_eta_min,sd_eta_max,sd_cosine,ok)
        call require(ok,'SR gradient-angle learning rate');used_eta=sd%rate
      end if
      if(optimizer=='SD')then
        ! The same global gradient is available on every rank. Updating this
        ! tiny state on each rank makes every rank checkpoint self-contained.
        call sd_propose(sd,g,sd_accel,sd_eta_min,sd_eta_max,used_step*sqrt(sum(theta**2)), &
          delta,sd_cosine,sd_clip_scale,ok)
        used_eta=sd%rate;eig=0;nret=0
      else if(rank==0)then
        if(optimizer=='LBFGS')then
          call lbfgs_propose(lbfgs,theta(ix),g,used_eta,used_step*sqrt(sum(theta**2)), &
            delta,ok,pair_accepted,used_fallback,clipped)
          eig=0;nret=-1
        else
          call sr_direction(theta(ix),mu,cov,g,all_active,used_eta,cutoff,regularizer, &
            used_step*sqrt(sum(theta**2)),delta,eig,nret,ok,remove_radial=.false.,clip_scale=sr_clip_scale)
        end if
      end if
      call MPI_BCAST(ok,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr);call require(ok,'optimizer direction')
      call MPI_BCAST(delta,np,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(nret,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(sr_clip_scale,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      t_solve=MPI_WTIME()-t_solve;stepnorm=sqrt(sum(delta**2));gnorm=sqrt(sum(g**2));gnoise=sqrt(sum(gse**2))
      call cpu_time(solve_cpu_end)
      if(rank==0)write(*,'(a,i0,a,es12.4,a,es12.4)')'OPTIMIZER_TIME epoch=',epoch, &
        ' cpu_s=',solve_cpu_end-solve_cpu_start,' wall_s=',t_solve
      if(nh<window_size)then
        nh=nh+1;hist(nh)=mean_e
        move_hist(nh)=merge(1,0,previous_step_accepted)
      else
        hist(:window_size-1)=hist(2:window_size);hist(window_size)=mean_e
        move_hist(:window_size-1)=move_hist(2:window_size);move_hist(window_size)=merge(1,0,previous_step_accepted)
      end if
      energy_span=huge(1.0_dp)
      if(nh==window_size)energy_span=maxval(hist(:window_size))-minval(hist(:window_size))
      candidate=nh==window_size.and.energy_span<active_energy_tol
      gradient_max_abs=maxval(abs(g))
      if(gradient_stop_only)then
        if(energy_span_only)then
          candidate=candidate.and.gradient_max_abs<gradient_tol
        else
          candidate=gradient_max_abs<gradient_tol
        end if
      end if
      if(gradient_energy_stop)call gradient_energy_pair_stop(nh>=2,mean_e,se_e,last_e,last_se,g,gse, &
        gradient_tol,active_energy_tol,candidate,gradient_excess,energy_change,energy_change_limit)
      if(continuous_gradient_relay)then
        gradient_excess=maxval(max(abs(g)-2*gse,0._dp))
        if(nh>=2)energy_change=abs(mean_e-last_e)
        candidate=.false.
      end if
      if(gradient_relay_scan)call gradient_relay_decision(g,gse,gradient_tol,relay_gradient_tol,ns,max_samples, &
        epoch,max_epochs,candidate,relay_promote,relay_capped,gradient_excess)
      if(adaptive_samples)candidate=candidate.and.ns==max_samples
      if(.not.single_stop_mode)then
        candidate=candidate.and.epoch>=min_epochs.and.se_e<=active_error_tol.and.ess>=min_ess.and. &
          nret>0.and.gnorm<=max(gradient_noise_factor*gnoise,1e-12_dp)
        if(ip==1.and.precision_level==0)candidate=candidate.and.epoch>=initial_min_epochs
        if(precision_level==1)candidate=candidate.and.refinement_epoch>=fine_min_epochs
      end if
      ! A warm start can form a short plateau before leaving its initial basin.
      ! Respect the requested minimum also in the energy-window/gradient mode.
      candidate=candidate.and.epoch>=min_epochs
      stalled_window=.false.
      if(line_search)then
        ! Count moves BETWEEN energies, not the move into the first energy.
        stalled_window=candidate.and.sum(move_hist(2:window_size))==0
        if(stalled_window)candidate=.false.
        if(candidate)then
          delta=0
        else
          call choose_sr_trial()
        end if
        stepnorm=sqrt(sum(delta**2))
      end if
      last_e=mean_e;last_se=se_e;last_ess=ess
      last_epoch_cost=MPI_WTIME()-t_epoch;last_epoch_samples=ns
      call MPI_ALLREDUCE(MPI_IN_PLACE,last_epoch_cost,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
      if(rank==0)then
        open(newunit=u,file=trim(point_dir)//'/epochs.csv',position='append')
        if(compact_output)then
          write(u,'(i0,",",i0,3(",",es20.11),",",i0,",",es20.11,",",l1)') &
            epoch,ns,mean_e,se_e,merge(energy_span,-1.0_dp,nh==window_size),nh,MPI_WTIME()-t0,candidate
        else
          write(u,'(i0,",",i0,6(",",es20.11),",",i0,4(",",es20.11),",",l1)') &
            epoch,ns,mean_e,se_e,ess,gnorm,gnoise,stepnorm,nret,real(accepted,dp)/max(1,attempted), &
            t_sample,t_solve,MPI_WTIME()-t0,candidate
        end if
        close(u)
        if(optimizer=='SD')call write_sd_step(.not.candidate)
        if(optimizer=='SRANGLE')call write_sr_angle_step(.not.candidate)
        if(gradient_energy_stop)call write_pair_stop_diagnostics()
        if(.not.compact_output)then
          call write_channel_diagnostics()
          call write_optimizer_diagnostics()
        end if
        open(newunit=u,file=trim(point_dir)//'/gradients.dat',position='append')
        if(compact_output)then
          write(u,'(i0,*(1x,es20.11))')epoch,g
        else
          write(u,'(i0,*(1x,es20.11))')epoch,g,gse
        end if
        close(u)
        if(optimizer=='SRANGLE'.or.continuous_gradient_relay.or.gradient_relay_scan.or. &
          (energy_span_only.and.gradient_stop_only))then
          open(newunit=u,file=trim(point_dir)//'/gradient_errors.dat',position='append')
          write(u,'(i0,*(1x,es20.11))')epoch,gse
          close(u)
        end if
        if(continuous_gradient_relay.or.gradient_relay_scan.or.(energy_span_only.and.gradient_stop_only))then
          open(newunit=u,file=trim(point_dir)//'/amplitudes.dat',position='append')
          write(u,'(i0,*(1x,es25.16))')epoch,theta
          close(u)
          call write_optimizer_diagnostics()
        end if
        write(*,'(a,i0,a,i0,a,es16.8,a,es11.3,a,i0)')'epoch=',epoch,' samples=',ns,' E/site=',mean_e, &
          ' SE=',se_e,' modes=',nret
      end if
      if(gradient_relay_scan.and.relay_capped)then
        ! Keep the amplitude whose gradient was actually evaluated on the last allowed round.
        phase=2;epoch=epoch+1;call save_checkpoint();cycle
      end if
      if(line_search.and.stalled_window.and..not.last_trial_accepted)then
        previous_step_accepted=.false.;epoch=epoch+1
        call save_checkpoint();state='line_search_unresolved';stopped=.true.;exit
      end if
      if(.not.single_stop_mode.and..not.candidate.and.ns>=max_samples.and.nh==window_size.and.se_e>active_error_tol.and. &
          energy_span<3*se_e.and.gnorm<=gradient_noise_factor*gnoise)then
        call save_checkpoint();state='needs_more_sampling';stopped=.true.;exit
      end if
      if(candidate.and.enable_refinement.and.precision_level==0)then
        do_refine=hist(1)-hist(window_size)>fine_energy_tol
        if(abs(baseline_E(ip))<1e10_dp)do_refine=do_refine.or. &
          abs(mean_e-baseline_E(ip))<=max(competition_tol,3*sqrt(se_e**2+baseline_SE(ip)**2))
        if(do_refine)then
          precision_level=1;refinement_epoch=0;nh=0;ns=max(ns,fine_start_samples)
          used_eta=min(used_eta,fine_eta);used_step=min(used_step,fine_max_step)
          epoch=epoch+1;call save_checkpoint()
          if(rank==0)write(*,'(a,f8.6,a,es12.4)')'FINE_REFINEMENT J2=',j2_values(ip),' energy_window_target=',fine_energy_tol
          cycle
        end if
      end if
      if(candidate)then
        phase=1;epoch=epoch+1;call save_checkpoint();cycle
      end if
      theta(ix)=theta(ix)+delta;theta(1)=1;call update_matrix()
      if(line_search)previous_step_accepted=last_trial_accepted
      ! Keep the coarse step while energy is still falling. Increase sampling
      ! only once the recent energy change is comparable to its noise/target.
      noise_floor=max(active_energy_tol,3*se_e)
      if(.not.single_stop_mode.and.nh==window_size.and.epoch>=min_epochs.and.energy_span<noise_floor.and. &
          (se_e>active_error_tol.or.ess<min_ess).and.ns<max_samples)then
        ns=min(max_samples,2*ns);nh=0
      end if
      if(adaptive_samples)then
        next_ns=next_sample_count(ns,max_samples,blocks,hist(:nh),energy_tol,se_e)
        if(next_ns>ns)then
          if(rank==0)write(*,'(a,i0,a,i0,a,i0)')'SAMPLING_PROMOTION after_epoch=',epoch,' from=',ns,' to=',next_ns
          ns=next_ns;nh=0;hist=0;move_hist=0;call lbfgs_reset(lbfgs);call sd_reset(sd)
        end if
      end if
      if(gradient_relay_scan.and.relay_promote)then
        if(rank==0)write(*,'(a,i0,a,i0,a,i0,a,es12.4)') &
          'SAMPLING_PROMOTION after_epoch=',epoch,' from=',ns,' to=',max_samples,' gradient_excess_1sigma=',gradient_excess
        ns=max_samples;nh=0;hist=0;move_hist=0;call lbfgs_reset(lbfgs)
      end if
      if(continuous_gradient_relay.and.ns<max_samples.and.gradient_excess<gradient_tol)then
        if(rank==0)write(*,'(a,i0,a,i0,a,i0,a,es12.4)') &
          'SAMPLING_PROMOTION after_epoch=',epoch,' from=',ns,' to=',max_samples,' gradient_excess=',gradient_excess
        ns=max_samples;nh=0;hist=0;move_hist=0
        call lbfgs_reset(lbfgs)
      end if
      epoch=epoch+1;updates=updates+1;call save_checkpoint();call write_status()
      if(stop_after_updates>0.and.updates>=stop_after_updates)then
        state='test_checkpoint';stopped=.true.;exit
      end if
    end do optimize_point
    if(passed.or.(gradient_relay_scan.and.point_measured))then
      completed_points=ip
      if(rank==0)then
        if(force_initial_measurement.and.ip==1)then
          write(*,'(a,f8.6,a,es16.8,a,es11.3)')'POINT_EARLY_MEASURED J2=',j2_values(ip),' E/site=',e_final,' SE=',se_final
        else if(gradient_relay_scan.and..not.passed)then
          write(*,'(a,f8.6,a,es16.8,a,es11.3)')'POINT_EPOCH_LIMIT J2=',j2_values(ip),' E/site=',e_final,' SE=',se_final
        else
          write(*,'(a,f8.6,a,es16.8,a,es11.3)')'POINT_CONVERGED J2=',j2_values(ip),' E/site=',e_final,' SE=',se_final
        end if
      end if
      if(stripe_stop_mode/=0.and..not.(force_initial_measurement.and.ip==1))then
        if(stripe_boundary_reached(final_physical_info))then
          state='stripe_boundary_found';stopped=.true.
          call save_checkpoint()
          call write_stripe_boundary(final_physical_info)
          exit scan_points
        end if
      end if
      ip=ip+1;epoch=1;ns=base_samples;nh=0;phase=0;used_eta=eta;used_step=max_step
      precision_level=0;refinement_epoch=0;gradient_max_abs=0
      gradient_excess=0;energy_change=-1;energy_change_limit=0;inherited_stop_window=0;inherited_stop_span=-1
      hist=0;move_hist=0;previous_step_accepted=.false.;call lbfgs_reset(lbfgs);call sd_reset(sd,eta)
      call save_checkpoint()
      if(ip>npoints)finished=.true.
    end if
  end do scan_points
  if(finished)state='scan_complete'
  call write_status()
  if(rank==0)write(*,'(a,a,a,i0)')'NATIVE_SCAN_END state=',trim(state),' completed_points=',completed_points
  call MPI_FINALIZE(ierr)
contains
  subroutine require(value,message)
    logical,intent(in)::value
    character(*),intent(in)::message
    if(.not.value)then
      write(*,'(a,i0,2a)')'ERROR rank=',rank,' ',trim(message);call MPI_ABORT(MPI_COMM_WORLD,2,ierr)
    end if
  end subroutine
  subroutine update_matrix()
    if(allocated(a))deallocate(a)
    call unpack_amplitudes(n,theta,a)
  end subroutine
  function boolean(value)result(s)
    logical,intent(in)::value
    character(5)::s
    s='false';if(value)s='true '
  end function
  subroutine write_pair_stop_diagnostics()
    integer::iu
    logical::found
    inquire(file=trim(point_dir)//'/convergence.csv',exist=found)
    open(newunit=iu,file=trim(point_dir)//'/convergence.csv',position='append')
    if(.not.found)write(iu,'(a)')'epoch,gradient_max_abs,gradient_excess_2sigma,gradient_tol,energy_change,energy_change_limit,pass'
    write(iu,'(i0,5(",",es20.11),",",l1)')epoch,gradient_max_abs,gradient_excess,gradient_tol,energy_change,energy_change_limit,candidate
    close(iu)
  end subroutine
  subroutine write_channel_diagnostics()
    logical::aa(np),bb(np),found
    integer::iu
    real(dp)::max_eig,min_kept
    aa=modulo(model%x(pi(ix))+model%y(pi(ix)),2)==0.and.modulo(model%x(pj(ix))+model%y(pj(ix)),2)==0
    bb=modulo(model%x(pi(ix))+model%y(pi(ix)),2)==1.and.modulo(model%x(pj(ix))+model%y(pj(ix)),2)==1
    max_eig=maxval(eig);min_kept=0
    if(nret>0)min_kept=minval(eig,mask=eig>cutoff*max_eig.and.eig>0)
    inquire(file=trim(point_dir)//'/channels.csv',exist=found)
    open(newunit=iu,file=trim(point_dir)//'/channels.csv',position='append')
    if(.not.found)write(iu,'(a)')'epoch,precision_level,AA_norm,BB_norm,AA_gradient_norm,BB_gradient_norm,'// &
      'AA_step_norm,BB_step_norm,min_retained_metric_eigenvalue,max_metric_eigenvalue'
    write(iu,'(i0,",",i0,8(",",es20.11))')epoch,precision_level,sqrt(sum(pack(theta(ix),aa)**2)), &
      sqrt(sum(pack(theta(ix),bb)**2)),sqrt(sum(pack(g,aa)**2)),sqrt(sum(pack(g,bb)**2)), &
      sqrt(sum(pack(delta,aa)**2)),sqrt(sum(pack(delta,bb)**2)),min_kept,max_eig
    close(iu)
  end subroutine
  subroutine write_optimizer_diagnostics()
    integer::iu
    logical::found
    real(dp)::span_out
    span_out=-1
    if(nh==window_size)span_out=energy_span
    inquire(file=trim(point_dir)//'/optimizer.csv',exist=found)
    open(newunit=iu,file=trim(point_dir)//'/optimizer.csv',position='append')
    if(.not.found)write(iu,'(a)')'epoch,optimizer,window_size,window_count,energy_span,energy_tol,'// &
      'window_pass,lbfgs_pairs,pair_accepted,descent_fallback,step_clipped'
    write(iu,'(i0,3a,i0,a,i0,2(a,es25.16),3a,i0,6a)')epoch,',',trim(optimizer),',',window_size,',',nh, &
      ',',span_out,',',active_energy_tol,',',trim(boolean(candidate)),',',lbfgs%nstored, &
      ',',trim(boolean(pair_accepted)),',',trim(boolean(used_fallback)),',',trim(boolean(clipped))
    close(iu)
  end subroutine
  subroutine sample_modular_objective(independent)
    ! The driver selects budgets and updates parameters; the oracle owns all
    ! sampling, Hamiltonian evaluation, weighted moments and uncertainty.
    logical,intent(in)::independent
    type(objective_options_t)::opt
    type(objective_info_t)::info
    type(objective_state_t)::chain
    real(dp)::eg,gg(m),sm(m,m),mm(m)
    integer::nr
    opt%lx=lx;opt%ly=ly;opt%stride=stride;opt%blocks=blocks
    opt%pilot_samples=pilot_samples;opt%guide_fraction=guide_fraction
    opt%measure_spin_structure=measure_spin_structure;opt%measure_marshall_sign=measure_marshall_sign
    opt%seed=seed+(ip-1)*100003;opt%burn_steps=burn_steps
    opt%samples_per_rank=ns;opt%compute_gradient=.true.
    if(line_search)opt%bank_samples_per_rank=probe_samples
    call timing_set_epoch(epoch,ip,j2_values(ip),j3_values(ip))
    if(independent)then
      opt%seed=seed+7000001+ip*100003+epoch*101
      opt%burn_steps=2*burn_steps;opt%samples_per_rank=measure_samples
      opt%compute_gradient=.false.;opt%bank_samples_per_rank=0
      call evaluate_objective(j2_values(ip),j3_values(ip),theta,eg,gg,opt,MPI_COMM_WORLD,info,chain)
    else
      chain%spin=spin
      call random_seed(size=nr);allocate(chain%rng(nr));call random_seed(get=chain%rng)
      if(optimizer=='SD'.or.optimizer=='LBFGS')then
        ! No metric argument: the oracle omits the covariance Gram matrix.
        call evaluate_objective(j2_values(ip),j3_values(ip),theta,eg,gg,opt,MPI_COMM_WORLD,info,chain,mean_derivative=mm)
      else
        call evaluate_objective(j2_values(ip),j3_values(ip),theta,eg,gg,opt,MPI_COMM_WORLD,info,chain,sm,mm,step_bank)
      end if
    end if
    call require(info%ok,trim(info%message))
    if(rank==0)then
      if(measure_spin_structure.or.measure_marshall_sign)call write_physical_diagnostics(info,independent,eg)
      if(measure_amplitude_sign)then
        if(independent)then
          call write_amplitude_sign(trim(point_dir)//'/amplitude_sign.csv',theta,lx,ly,'independent',epoch-1)
        else
          call write_amplitude_sign(trim(point_dir)//'/amplitude_sign.csv',theta,lx,ly,'training',epoch)
        end if
      end if
    end if
    if(rank==0)write(*,'(a,i0,a,es11.3,a,es11.3,a,3(es11.3,1x))') &
      'ORACLE nodes=',info%node_samples,' mean_weight=',info%mean_weight,' ESS=',info%effective_samples, &
      ' pilot_sample_stats_s=',info%pilot_seconds,info%sampling_seconds,info%statistics_seconds

    if(independent)then
      final_physical_info=info
      e_final=eg;se_final=info%energy_stderr;ess_final=info%effective_samples
      part_final=info%energy_parts;measured_samples=measure_samples
      if(rank==0)write(*,'(a,i0,a,es12.4)')'INDEPENDENT_SAMPLES_PER_CHAIN=',measured_samples,' stderr=',se_final
    else
      spin=chain%spin;call random_seed(put=chain%rng)
      mean_e=eg;se_e=info%energy_stderr;ess=info%effective_samples
      g=gg(ix);gse=info%gradient_stderr(ix);mu=mm(ix)
      if(optimizer=='SD'.or.optimizer=='LBFGS')then;cov=0;else;cov=sm(ix,ix);end if
      attempted=burn_steps+ns*stride;accepted=nint(attempted*info%acceptance)
    end if
  end subroutine
  subroutine write_physical_diagnostics(info,independent,energy)
    type(objective_info_t),intent(in)::info
    logical,intent(in)::independent
    real(dp),intent(in)::energy
    integer::iu,kq,measured_epoch,peak_index,stripe_index,neel_index
    logical::found
    character(12)::stage
    character(1200)::spin_file
    stage='training';measured_epoch=epoch
    if(independent)then
      stage='independent';measured_epoch=epoch-1
    end if
    inquire(file=trim(point_dir)//'/physical_diagnostics.csv',exist=found)
    open(newunit=iu,file=trim(point_dir)//'/physical_diagnostics.csv',position='append')
    if(.not.found)then
      write(iu,'(a)',advance='no')'stage,epoch,J2,J3,E_site,stderr,samples'
      if(info%spin_structure_measured)then
        do kq=1,size(info%spin_structure)
          write(iu,'(a,i0,a,i0)',advance='no')',S_pi_qy',kq-1,',SE_S_pi_qy',kq-1
        end do
        write(iu,'(a)',advance='no')',full_peak_qx_index,full_peak_qy_index,full_peak_S,full_peak_SE,peak_minus_stripe_SE,S_0_pi,SE_S_0_pi'
      end if
      if(info%marshall_sign_measured)write(iu,'(a)',advance='no') &
        ',marshall_mean,marshall_stderr,marshall_abs_mean,marshall_minority_weight'
      write(iu,*)
    end if
    write(iu,'(a,",",i0,4(",",es25.16),",",i0)',advance='no') &
      trim(stage),measured_epoch,j2_values(ip),j3_values(ip),energy,info%energy_stderr,info%number_samples
    if(info%spin_structure_measured)then
      do kq=1,size(info%spin_structure)
        write(iu,'(2(",",es25.16))',advance='no')info%spin_structure(kq),info%spin_structure_stderr(kq)
      end do
      stripe_index=1+lx/2
      peak_index=maxloc(info%spin_structure_all,dim=1)
      if(info%spin_structure_all(stripe_index)>=maxval(info%spin_structure_all))peak_index=stripe_index
      write(iu,'(2(",",i0),5(",",es25.16))',advance='no') &
        modulo(peak_index-1,lx),(peak_index-1)/lx,info%spin_structure_all(peak_index), &
        info%spin_structure_all_stderr(peak_index),info%spin_difference_from_stripe_stderr(peak_index), &
        info%spin_structure_all(1+lx*(ly/2)),info%spin_structure_all_stderr(1+lx*(ly/2))
    end if
    if(info%marshall_sign_measured)write(iu,'(4(",",es25.16))',advance='no') &
      info%marshall_mean,info%marshall_stderr,abs(info%marshall_mean),max(0.0_dp,(1-abs(info%marshall_mean))/2)
    write(iu,*)
    close(iu)
    ! Save the full momentum grid of each evaluated amplitude.
    if(info%spin_structure_measured)then
      spin_file=trim(point_dir)//'/spin_structure_'//trim(stage)//'.csv'
      inquire(file=trim(spin_file),exist=found)
      open(newunit=iu,file=trim(spin_file),position='append')
      if(.not.found)then
        write(iu,'(a)',advance='no')'stage,epoch,J2,J3,samples,qx_index,qy_index,qx_over_pi,qy_over_pi,S_q,stderr'
        if(allocated(info%spin_difference_from_neel_stderr)) &
          write(iu,'(a)',advance='no')',delta_S_vs_neel,delta_S_vs_neel_stderr'
        write(iu,'(a)')''
      end if
      neel_index=1+lx/2+lx*(ly/2)
      do kq=1,size(info%spin_structure_all)
        write(iu,'(a,",",i0,2(",",es25.16),3(",",i0),4(",",es25.16))',advance='no') &
          trim(stage),measured_epoch,j2_values(ip),j3_values(ip),info%number_samples, &
          modulo(kq-1,lx),(kq-1)/lx,2.0_dp*modulo(kq-1,lx)/lx, &
          2.0_dp*((kq-1)/lx)/ly,info%spin_structure_all(kq),info%spin_structure_all_stderr(kq)
        if(allocated(info%spin_difference_from_neel_stderr))write(iu,'(2(",",es25.16))',advance='no') &
          info%spin_structure_all(kq)-info%spin_structure_all(neel_index),info%spin_difference_from_neel_stderr(kq)
        write(iu,'(a)')''
      end do
      close(iu)
    end if
  end subroutine write_physical_diagnostics
  logical function stripe_boundary_reached(info)result(reached)
    type(objective_info_t),intent(in)::info
    integer::stripe_index
    logical::stripe_dominates
    stripe_index=1+lx/2
    stripe_dominates=info%spin_structure_all(stripe_index)>=maxval(info%spin_structure_all)
    ! Only point-estimate dominance is a gate. Its uncertainty is reported.
    reached=(stripe_stop_mode==1.and..not.stripe_dominates).or. &
            (stripe_stop_mode==-1.and.stripe_dominates)
  end function stripe_boundary_reached
  subroutine write_stripe_boundary(info)
    type(objective_info_t),intent(in)::info
    integer::iu,stripe_index,other_index,peak_index
    real(dp)::other_values(size(info%spin_structure_all)),difference,difference_se
    logical::unresolved
    character(24)::peak_class
    if(rank/=0)return
    stripe_index=1+lx/2
    other_values=info%spin_structure_all;other_values(stripe_index)=-huge(1.0_dp)
    other_index=maxloc(other_values,dim=1)
    peak_index=maxloc(info%spin_structure_all,dim=1)
    if(info%spin_structure_all(stripe_index)>=maxval(info%spin_structure_all))peak_index=stripe_index
    peak_class='off_stripe_peak'
    if(peak_index==stripe_index)peak_class='stripe_pi_0'
    if(peak_index==1+lx*(ly/2))peak_class='rotated_stripe'
    difference=info%spin_structure_all(stripe_index)-info%spin_structure_all(other_index)
    difference_se=info%spin_difference_from_stripe_stderr(other_index)
    unresolved=abs(difference)<=2*difference_se
    open(newunit=iu,file=trim(output_dir)//'/boundary.json.tmp',status='replace')
    write(iu,'(a)')'{"state":"stripe_boundary_found",'
    write(iu,'(a,f12.8,a,f12.8,a)')'"J2":',j2_values(ip),',"J3":',j3_values(ip),','
    write(iu,'(a,i0,a,i0,a,i0,a)')'"stripe_stop_mode":',stripe_stop_mode,',"point_index":',ip,',"epoch":',epoch-1,','
    write(iu,'(a)')'"independent_measurement":true,"optimization_quality_pass":true,"significance_gate":false,'
    write(iu,'(a)')'"scope":"First sampled peak-dominance change along this optimized finite-size branch; not a thermodynamic phase boundary",'
    write(iu,'(a,es25.16,a,es25.16,a)')'"E_site":',e_final,',"stderr_site":',se_final,','
    write(iu,'(a,es25.16,a,es25.16,a)')'"S_pi_0":',info%spin_structure_all(stripe_index), &
      ',"S_pi_0_stderr":',info%spin_structure_all_stderr(stripe_index),','
    write(iu,'(a,es25.16,a,es25.16,a)')'"S_0_pi":',info%spin_structure_all(1+lx*(ly/2)), &
      ',"S_0_pi_stderr":',info%spin_structure_all_stderr(1+lx*(ly/2)),','
    write(iu,'(3a)')'"winner_class":"',trim(peak_class),'",'
    write(iu,'(a,i0,a,i0,a)')'"winner_q_indices":[',modulo(peak_index-1,lx),',',(peak_index-1)/lx,'],'
    write(iu,'(a,es25.16,a,es25.16,a)')'"global_max_S":',info%spin_structure_all(peak_index), &
      ',"global_max_stderr":',info%spin_structure_all_stderr(peak_index),','
    write(iu,'(a,i0,a,i0,a)')'"best_other_q_indices":[',modulo(other_index-1,lx),',',(other_index-1)/lx,'],'
    write(iu,'(a,es25.16,a,es25.16,a)')'"stripe_minus_best_other":',difference,',"difference_stderr":',difference_se,','
    write(iu,'(3a)')'"unresolved_2sigma":',trim(boolean(unresolved)),','
    write(iu,'(a)')'"q_order":"qx_index fastest; qx=2*pi*qx_index/Lx, qy=2*pi*qy_index/Ly",'
    write(iu,'(a)',advance='no')'"all_q_S":['
    write(iu,'(*(es25.16,:,","))',advance='no')info%spin_structure_all
    write(iu,'(a)')'],'
    write(iu,'(a)',advance='no')'"all_q_stderr":['
    write(iu,'(*(es25.16,:,","))',advance='no')info%spin_structure_all_stderr
    write(iu,'(a)')'],'
    write(iu,'(3a)')'"amplitude_file":"',trim(point_label)//'/independent_amplitudes.dat','",'
    write(iu,'(3a)')'"measurement_file":"',trim(point_label)//'/measurement.json','"}'
    close(iu)
    call replace_file(trim(output_dir)//'/boundary.json.tmp',trim(output_dir)//'/boundary.json',ok)
    call require(ok,'stripe boundary result commit')
    write(*,'(a,f8.6,a,f8.6,a,es12.4,2a)')'STRIPE_BOUNDARY J2=',j2_values(ip),' J3=',j3_values(ip), &
      ' stripe_minus_best_other=',difference,' winner=',trim(peak_class)
  end subroutine write_stripe_boundary
  subroutine write_sd_step(applied)
    logical,intent(in)::applied
    logical::found
    integer::iu
    inquire(file=trim(point_dir)//'/sd_steps.csv',exist=found)
    open(newunit=iu,file=trim(point_dir)//'/sd_steps.csv',position='append')
    if(.not.found)write(iu,'(a)')'epoch,nominal_eta,gradient_cosine,clip_scale,effective_eta,step_norm,applied'
    write(iu,'(i0,5(",",es25.16),",",l1)')epoch,used_eta,sd_cosine,sd_clip_scale,used_eta*sd_clip_scale,stepnorm,applied
    close(iu)
  end subroutine
  subroutine write_sr_angle_step(applied)
    logical,intent(in)::applied
    logical::found
    integer::iu
    inquire(file=trim(point_dir)//'/sr_angle_steps.csv',exist=found)
    open(newunit=iu,file=trim(point_dir)//'/sr_angle_steps.csv',position='append')
    if(.not.found)write(iu,'(a)')'epoch,nominal_eta,gradient_cosine,clip_scale,effective_eta,step_norm,gradient_norm,retained_modes,applied'
    write(iu,'(i0,6(",",es25.16),",",i0,",",l1)')epoch,used_eta,sd_cosine,sr_clip_scale, &
      used_eta*sr_clip_scale,stepnorm,gnorm,nret,applied
    close(iu)
  end subroutine
  subroutine choose_sr_trial()
    real(dp),allocatable::steps(:,:),xa(:,:),xf(:,:),factors(:),effective(:)
    real(dp)::base_delta(np),base_eta,selected_factor,de,ds,overlap,elapsed,started,tried(5),tolerance
    type(candidate_result_t)::trial
    integer::nc,choice,group,jc,count_evaluated,iu,ntried,nkeep,keep(3),jt
    logical::policy_ok,accepted_step,backtracked,found,duplicate
    call require(step_bank%ready,'line-search sample bank missing')
    base_delta=delta;base_eta=used_eta;selected_factor=0;de=0;ds=0;overlap=0
    started=MPI_WTIME();count_evaluated=0;ntried=0;accepted_step=.false.;backtracked=.false.
    do group=1,2
      if(group==1)then
        factors=min([1.0_dp,2.0_dp,3.0_dp],probe_eta_max/base_eta)
      else
        backtracked=.true.
        factors=max([.5_dp,.25_dp],probe_eta_min/base_eta)
      end if
      call make_step_candidates(theta(ix),base_delta,all_active,factors,used_step*sqrt(sum(theta**2)), &
        steps,xa,effective,nc,policy_ok,metric=cov,metric_radius=probe_radius)
      call require(policy_ok,'line-search candidate direction')
      if(nc==0)exit
      ! Learning-rate bounds or clipping can make a fallback identical to a
      ! main candidate. Reusing that rejection costs no extra energy calls.
      nkeep=0
      do jc=1,nc
        duplicate=.false.
        do jt=1,ntried
          tolerance=64*epsilon(1.0_dp)*max(tiny(1.0_dp),abs(effective(jc)),abs(tried(jt)))
          if(abs(effective(jc)-tried(jt))<=tolerance)duplicate=.true.
        end do
        if(.not.duplicate)then
          nkeep=nkeep+1;keep(nkeep)=jc
        end if
      end do
      if(nkeep==0)exit
      steps=steps(:,keep(:nkeep));xa=xa(:,keep(:nkeep));effective=effective(keep(:nkeep));nc=nkeep
      tried(ntried+1:ntried+nc)=effective;ntried=ntried+nc
      if(allocated(xf))deallocate(xf)
      allocate(xf(m,nc))
      do jc=1,nc
        xf(:,jc)=theta;xf(ix,jc)=xa(:,jc)
      end do
      call evaluate_candidates(step_bank,xf,MPI_COMM_WORLD,trial)
      call require(trial%ok,trim(trial%message))
      count_evaluated=count_evaluated+nc
      if(rank==0)call select_step(trial%delta_E,trial%delta_SE,trial%ess_fraction,trial%valid, &
        effective,choice,z_score=probe_z,min_ess_fraction=probe_min_ess)
      call MPI_BCAST(choice,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      if(choice>0)then
        delta=steps(:,choice);selected_factor=effective(choice)
        de=trial%delta_E(choice);ds=trial%delta_SE(choice);overlap=trial%ess_fraction(choice)
        used_eta=min(probe_eta_max,max(probe_eta_min,base_eta*sr_clip_scale*selected_factor))
        accepted_step=.true.;exit
      end if
    end do
    if(.not.accepted_step)then
      delta=0;used_eta=max(probe_eta_min,.5_dp*base_eta*sr_clip_scale)
    end if
    last_trial_accepted=accepted_step
    elapsed=MPI_WTIME()-started
    call MPI_ALLREDUCE(MPI_IN_PLACE,elapsed,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(rank==0)then
      inquire(file=trim(point_dir)//'/line_search.csv',exist=found)
      open(newunit=iu,file=trim(point_dir)//'/line_search.csv',position='append')
      if(.not.found)write(iu,'(a)')'epoch,base_eta,next_eta,selected_factor,base_clip_scale,accepted,backtracked,'// &
        'candidate_count,bank_samples_per_rank,paired_delta_E,paired_SE,ess_fraction,probe_seconds'
      write(iu,'(i0,4(",",es20.11),2(",",l1),2(",",i0),4(",",es20.11))') &
        epoch,base_eta,used_eta,selected_factor,sr_clip_scale,accepted_step,backtracked,count_evaluated,step_bank%nsamples,de,ds,overlap,elapsed
      close(iu)
      write(*,'(a,i0,a,l1,a,es11.3,a,es11.3,a,es11.3)')'SR_TRIAL epoch=',epoch, &
        ' accepted=',accepted_step,' factor=',selected_factor,' paired_delta=',de,' next_eta=',used_eta
    end if
  end subroutine
  subroutine energy_statistics(series,avg,se,neff)
    real(dp),intent(in)::series(:)
    real(dp),intent(out)::avg,se,neff
    real(dp)::em,var,tau
    integer::nsamp
    nsamp=size(series);em=sum(series)/nsamp;var=sum((series-em)**2)/max(1,nsamp-1)
    tau=statistical_inefficiency(series)
    call MPI_ALLGATHER(em,1,MPI_DOUBLE_PRECISION,chainmean,1,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,ierr)
    call MPI_ALLGATHER(var,1,MPI_DOUBLE_PRECISION,chainvar,1,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,ierr)
    call MPI_ALLGATHER(tau,1,MPI_DOUBLE_PRECISION,taus,1,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,ierr)
    avg=sum(chainmean)/nproc;neff=real(nsamp,dp)*nproc*nproc/sum(taus)
    se=sqrt(sum(chainvar*taus/nsamp))/nproc
    if(nproc>1)se=max(se,sqrt(sum((chainmean-avg)**2)/(nproc*(nproc-1.0_dp))))
  end subroutine
  subroutine statistics()
    real(dp)::gs(np),gq(np),gb(np),between(np),nb,nt
    integer::ib,bs,lo,hi
    nt=real(ns,dp)*nproc
    call energy_statistics(e(:ns),mean_e,se_e,ess)
    mu=sum(o(:,:ns),dim=2)
    call MPI_ALLREDUCE(MPI_IN_PLACE,mu,np,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr);mu=mu/nt
    do ib=1,ns
      o(:,ib)=o(:,ib)-mu
    end do
    if(optimizer=='SR')then
      cov=matmul(o(:,:ns),transpose(o(:,:ns)))
      call MPI_ALLREDUCE(MPI_IN_PLACE,cov,np*np,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr);cov=cov/nt
    else
      cov=0
    end if
    g=2*matmul(o(:,:ns),e(:ns)-mean_e);gb=g/ns;gs=gb;gq=gb**2
    call MPI_ALLREDUCE(MPI_IN_PLACE,gs,np,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE,gq,np,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    between=0
    if(nproc>1)between=sqrt(max(0.0_dp,gq-gs**2/nproc)/(nproc*(nproc-1.0_dp)))
    call MPI_ALLREDUCE(MPI_IN_PLACE,g,np,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr);g=g/nt
    gs=0;gq=0;bs=ns/blocks;nb=real(blocks,dp)*nproc
    do ib=1,blocks
      lo=(ib-1)*bs+1;hi=ib*bs;gb=2*matmul(o(:,lo:hi),e(lo:hi)-mean_e)/bs
      gs=gs+gb;gq=gq+gb**2
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE,gs,np,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE,gq,np,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    gse=sqrt(max(0.0_dp,gq-gs**2/nb)/(nb*(nb-1)))
    gse=max(between,gse*sqrt(max(1.0_dp,maxval(taus)/bs)))
    call require(all(ieee_is_finite(g)).and.all(ieee_is_finite(cov)),'nonfinite statistics')
  end subroutine
  subroutine independent_measurement()
    integer::saved_rng_size,ms(n),is,na,nt,previous_samples
    integer,allocatable::saved_rng(:)
    real(dp)::me(measure_samples),mp(2),sum_parts(2),ml,msign
    if(full_support)then
      call sample_modular_objective(.true.)
      return
    end if
    call random_seed(size=saved_rng_size);allocate(saved_rng(saved_rng_size));call random_seed(get=saved_rng)
    ms=0
    call initialize_chain(ms,a,seed+7000001+ip*100003+epoch*101+rank*104729,ml,msign,ok)
    call require(ok,'independent chain initialization')
    call exchange_steps(ms,a,ml,msign,2*burn_steps,na,nt,ok);call require(ok,'independent equilibration')
    sum_parts=0;previous_samples=0;measured_samples=min(measure_samples,measure_min_samples)
    if(single_stop_mode)measured_samples=measure_samples
    do
      do is=previous_samples+1,measured_samples
        call exchange_steps(ms,a,ml,msign,stride,na,nt,ok);call require(ok,'independent sampling')
        call local_energy(model,a,ms,ml,msign,mp,ok);call require(ok,'independent energy')
        me(is)=sum(mp);sum_parts=sum_parts+mp
      end do
      call energy_statistics(me(:measured_samples),e_final,se_final,ess_final)
      part_final=0
      call MPI_ALLREDUCE(sum_parts,part_final(:2),2,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
      part_final=part_final/(real(measured_samples,dp)*nproc)
      if(rank==0)write(*,'(a,i0,a,es12.4)')'INDEPENDENT_SAMPLES_PER_CHAIN=',measured_samples,' stderr=',se_final
      if(single_stop_mode)exit
      if(se_final<=measurement_error_tol.and.ess_final>=min_ess)exit
      if(measured_samples>=measure_samples)exit
      previous_samples=measured_samples;measured_samples=min(measure_samples,2*measured_samples)
    end do
    call random_seed(put=saved_rng)
  end subroutine
  subroutine write_measurement(quality)
    logical,intent(in)::quality
    integer::iu
    if(rank/=0)return
    open(newunit=iu,file=trim(point_dir)//'/independent_amplitudes.dat',status='replace')
    write(iu,*)n;write(iu,'(es25.16)')theta;close(iu)
    open(newunit=iu,file=trim(point_dir)//'/measurement.json.tmp',status='replace')
    write(iu,'(a)')'{'
    write(iu,'(a,f12.8,a)')'"J2":',j2_values(ip),','
    write(iu,'(a,f12.8,a)')'"J3":',j3_values(ip),','
    write(iu,'(a,i0,a)')'"N":',n,', "J1":1, "space":"'//space//'", "boundary":"PBC",'
    write(iu,'(a,es25.16,a)')'"energy_per_site":',e_final,','
    write(iu,'(a,es25.16,a)')'"stderr":',se_final,','
    write(iu,'(a,es25.16,a)')'"J1_energy":',part_final(1),','
    write(iu,'(a,es25.16,a)')'"J2_energy":',part_final(2),','
    write(iu,'(a,es25.16,a)')'"J3_energy":',part_final(3),','
    write(iu,'(a,es25.16,a)')'"ESS":',ess_final,','
    if(force_initial_measurement.and.ip==1)then
      write(iu,'(a,i0,a)')'"samples":',measured_samples*nproc,', "epoch":null,'
    else
      write(iu,'(a,i0,a,i0,a)')'"samples":',measured_samples*nproc,', "epoch":',epoch-1,','
    end if
    write(iu,'(3a)')'"quality_pass":',trim(boolean(quality)),','
    write(iu,'(a,i0,a,es25.16,a,es25.16,a)')'"precision_level":',precision_level,', "optimization_energy_tol":',active_energy_tol, &
      ', "measurement_error_target":',measurement_error_tol,','
    if(abs(baseline_E(ip))<1e10_dp)then
      write(iu,'(a,es25.16,a,es25.16,a)')'"saved_B_energy":',baseline_E(ip),', "saved_B_stderr":',baseline_SE(ip),','
      write(iu,'(a,es25.16,a,es25.16,a)')'"C_minus_saved_B":',e_final-baseline_E(ip), &
        ', "difference_stderr":',sqrt(se_final**2+baseline_SE(ip)**2),','
    end if
    write(iu,'(3a)')'"optimizer":"',trim(optimizer),'",'
    if(optimizer=='SRANGLE')write(iu,'(a)')'"learning_rate_policy":"adjacent raw-gradient angle; SR metric direction",'
    write(iu,'(a,i0,a)')'"energy_window_size":',merge(inherited_stop_window,window_size,inherited_stop_window>0),','
    if(force_initial_measurement.and.ip==1)then
      write(iu,'(a)')'"energy_window_span":null, "user_early_exit":true,'
    else if(inherited_stop_window>0)then
      write(iu,'(a,es25.16,a)')'"energy_window_span":',inherited_stop_span,','
    else if(nh<window_size)then
      write(iu,'(a)')'"energy_window_span":null,'
    else
      write(iu,'(a,es25.16,a)')'"energy_window_span":',maxval(hist(:window_size))-minval(hist(:window_size)),','
    end if
    write(iu,'(3a)')'"independent_error_is_convergence_gate":',trim(boolean(.not.single_stop_mode)),','
    if(gradient_relay_scan)then
      write(iu,'(a,es25.16,a,es25.16,a)')'"optimization_gradient_tol":',gradient_tol, &
        ', "last_gradient_excess_1sigma":',gradient_excess,','
      if(max_epochs>0)then
        write(iu,'(a,i0,a)')'"maximum_optimization_epochs":',max_epochs,','
      else
        write(iu,'(a)')'"maximum_optimization_epochs":null,'
      end if
      if(quality)then
        write(iu,'(a)')'"termination_reason":"gradient_converged",'
      else
        write(iu,'(a)')'"termination_reason":"epoch_limit",'
      end if
      if(max_epochs>0)then
        write(iu,'(a)')'"criterion":"max(max(abs(G)-SE_G,0)) < gradient_tol on high samples, or epoch cap (quality_pass=false)",'
      else
        write(iu,'(a)')'"criterion":"max(max(abs(G)-SE_G,0)) < gradient_tol on high samples",'
      end if
    else if(force_initial_measurement.and.ip==1)then
      write(iu,'(a)')'"criterion":"user requested early measurement; original stopping condition not met",'
    else if(inherited_stop_window>0)then
      write(iu,'(a)')'"criterion":"inherited pending measurement: previous energy-window stop; new gradient-energy rule starts at the next point",'
    else if(gradient_energy_stop)then
      write(iu,'(a,es25.16,a,es25.16,a)')'"optimization_gradient_tol":',gradient_tol, &
        ', "last_gradient_excess_2sigma":',gradient_excess,','
      write(iu,'(a,es25.16,a,es25.16,a)')'"last_energy_change":',energy_change, &
        ', "last_energy_change_limit":',energy_change_limit,','
      write(iu,'(a)')'"criterion":"current max(abs(G)-2*SE_G,0)<gradient_tol AND adjacent two E/site changes<max(energy_tol,2*combined_SE); one passing pair; empirical coarse stop",'
    else if(gradient_stop_only.and.energy_span_only)then
      write(iu,'(a,es25.16,a,es25.16,a)')'"optimization_gradient_tol":',gradient_tol, &
        ', "last_gradient_max_abs":',gradient_max_abs,','
      write(iu,'(a)')'"criterion":"energy window span AND maximum absolute raw E/site gradient below thresholds",'
    else if(gradient_stop_only)then
      write(iu,'(a,es25.16,a,es25.16,a)')'"optimization_gradient_tol":',gradient_tol, &
        ', "last_gradient_max_abs":',gradient_max_abs,','
      write(iu,'(a)')'"criterion":"max absolute raw E/site gradient over free parameters below threshold; coarse stop; independent measurement is not gated",'
    else if(energy_span_only)then
      write(iu,'(a)')'"criterion":"only configured energy-window span; fixed-count independent measurement is reported, not gated",'
    else
      write(iu,'(a)')'"criterion":"energy span, energy error, ESS, gradient noise, fresh energy agreement",'
    end if
    write(iu,'(a,i0,a)')'"sampling_stride":',stride,','
    write(iu,'(a)')'"amplitude_file":"independent_amplitudes.dat"}'
    close(iu)
    call replace_file(trim(point_dir)//'/measurement.json.tmp',trim(point_dir)//'/measurement.json',ok)
    call require(ok,'measurement commit')
    write(*,'(a,es16.8,a,es11.3,2a)')'INDEPENDENT E/site=',e_final,' SE=',se_final,' pass=',trim(boolean(quality))
  end subroutine
  subroutine write_status()
    integer::iu
    if(rank/=0)return
    open(newunit=iu,file=trim(output_dir)//'/status.json.tmp',status='replace')
    write(iu,'(3a)')'{"state":"',trim(state),'",'
    write(iu,'(a,i0,a,i0,a,i0,a)')'"point_index":',ip,', "epoch":',epoch,', "completed_points":',completed_points,','
    if(ip<=npoints)write(iu,'(a,f12.8,a,f12.8,a)')'"J2":',j2_values(ip),', "J3":',j3_values(ip),','
    write(iu,'(a,i0,a,i0,a,i0,a)')'"ranks":',nproc,', "samples_per_chain":',ns,', "max_epochs":',max_epochs,','
    write(iu,'(a,i0,a)')'"sampling_stride":',stride,','
    if(adaptive_samples)then
      write(iu,'(a,i0,a,i0,a)')'"base_samples_per_chain":',base_samples,', "max_samples_per_chain":',max_samples,','
      write(iu,'(3a)')'"high_sample_stage":',trim(boolean(ns==max_samples)),','
    end if
    write(iu,'(a,i0,a,i0,a)')'"precision_level":',precision_level,', "refinement_epochs":',refinement_epoch,','
    write(iu,'(3a)')'"optimizer":"',trim(optimizer),'",'
    write(iu,'(a,i0,a,i0,a)')'"energy_window_size":',window_size,', "window_count":',nh,','
    write(iu,'(3a)')'"energy_span_only":',trim(boolean(energy_span_only)),','
    write(iu,'(3a)')'"gradient_stop_only":',trim(boolean(gradient_stop_only)),','
    write(iu,'(3a)')'"gradient_energy_stop":',trim(boolean(gradient_energy_stop)),','
    write(iu,'(3a)')'"continuous_gradient_relay":',trim(boolean(continuous_gradient_relay)),','
    if(energy_span_only.and.gradient_stop_only)then
      write(iu,'(a,es25.16,a)')'"energy_span_tolerance":',energy_tol,','
      write(iu,'(a)')'"stopping_policy":"energy window span AND max absolute raw gradient; then independently measure and continue",'
    end if
    if(gradient_relay_scan)then
      write(iu,'(3a)')'"high_sample_stage":',trim(boolean(ns==max_samples)),','
      write(iu,'(a)')'"gradient_relay_scan":true,'
      if(max_epochs>0)then
        write(iu,'(a)')'"stopping_policy":"one-sigma gradient at high samples, or epoch cap; then independently measure and continue",'
      else
        write(iu,'(a)')'"stopping_policy":"one-sigma gradient at high samples; then independently measure and continue",'
      end if
      write(iu,'(a,es25.16,a)')'"latest_gradient_excess_1sigma":',gradient_excess,','
    end if
    if(continuous_gradient_relay)then
      write(iu,'(3a)')'"high_sample_stage":',trim(boolean(ns==max_samples)),','
      if(base_samples==max_samples)then
        write(iu,'(a)')'"stopping_policy":"continuous fixed sampling until the wall-clock budget",'
      else
        write(iu,'(a)')'"stopping_policy":"continuous; gradient threshold only promotes the sample count",'
      end if
    end if
    write(iu,'(a,i0,a)')'"stripe_stop_mode":',stripe_stop_mode,','
    if(.not.gradient_relay_scan)write(iu,'(a,es25.16,a)')'"latest_gradient_excess_2sigma":',gradient_excess,','
    write(iu,'(a,es25.16,a,es25.16,a)')'"last_energy_change":',energy_change, &
      ', "last_energy_change_limit":',energy_change_limit,','
    write(iu,'(a,i0,a)')'"inherited_measurement_stop_window":',inherited_stop_window,','
    write(iu,'(a,es25.16,a,es25.16,a)')'"gradient_tolerance":',gradient_tol, &
      ', "latest_gradient_max_abs":',gradient_max_abs,','
    write(iu,'(3a)')'"adaptive_samples":',trim(boolean(adaptive_samples)),','
    write(iu,'(3a)')'"full_support_sampling":',trim(boolean(full_support)),','
    write(iu,'(a)')'"arithmetic":"real64_only",'
    if(optimizer=='SRANGLE')write(iu,'(a)')'"direction":"regularized SR inverse metric times energy gradient", "learning_rate_policy":"raw gradient angle",'
    write(iu,'(3a)')'"sr_line_search":',trim(boolean(line_search)),','
    if(optimizer=='SR'.or.optimizer=='SRANGLE')write(iu,'(a,es25.16,a)')'"next_sr_eta":',used_eta,','
    write(iu,'(a,es25.16,a)')'"optimizer_nominal_eta":',used_eta,','
    write(iu,'(a,es25.16,a)')'"elapsed_seconds":',MPI_WTIME()-t0,','
    write(iu,'(a,es25.16,a)')'"latest_training_energy":',last_e,'}'
    close(iu)
    call replace_file(trim(output_dir)//'/status.json.tmp',trim(output_dir)//'/status.json',ok)
    call require(ok,'status commit')
  end subroutine
  subroutine save_checkpoint()
    integer::iu,nr,previous
    real(dp)::checkpoint_cpu0,checkpoint_cpu1,checkpoint_wall0
    character(1024)::ck,previous_file
    call cpu_time(checkpoint_cpu0);checkpoint_wall0=MPI_WTIME()
    previous=slot;slot=1-slot
    call random_seed(size=nr);allocate(rng(nr));call random_seed(get=rng)
    write(ck,'(a,"/checkpoint_",i1,"_rank",i5.5,".dat")')trim(output_dir),slot,rank
    open(newunit=iu,file=trim(ck)//'.tmp',status='replace')
    write(iu,'(7(i0,1x),a,1x,a,1x,i0)')15,n,nproc,rank,lx,ly,npoints,space,trim(optimizer),history_size
    write(iu,*)energy_span_only,first_window,continuation_window
    write(iu,'(es25.16,3(1x,i0))')energy_tol,base_samples,measure_samples,lbfgs_memory
    write(iu,*)adaptive_samples,max_samples,full_support,guide_fraction,pilot_samples
    write(iu,*)line_search,probe_samples,probe_z,probe_min_ess,probe_eta_min,probe_eta_max,probe_radius
    write(iu,*)sd_accel,sd_eta_min,sd_eta_max
    write(iu,*)gradient_stop_only,gradient_tol,gradient_max_abs
    write(iu,*)gradient_energy_stop,gradient_excess,energy_change,energy_change_limit,inherited_stop_window,inherited_stop_span
    write(iu,*)continuous_gradient_relay
    write(iu,*)gradient_relay_scan,relay_gradient_tol,max_epochs
    write(iu,'(*(es25.16,1x))')j2_values(:npoints)
    write(iu,'(*(es25.16,1x))')j3_values(:npoints)
    write(iu,*)ip,epoch,ns,nh,phase,completed_points,precision_level,refinement_epoch
    write(iu,'(*(es25.16,1x))')last_e,last_se,last_ess,used_eta,used_step,hist
    write(iu,*)previous_step_accepted,move_hist
    write(iu,'(*(es25.16,1x))')theta
    write(iu,*)spin;write(iu,*)nr;write(iu,*)rng;deallocate(rng)
    if(rank==0.and.optimizer=='LBFGS')then
      call lbfgs_write(lbfgs,iu,ok);call require(ok,'L-BFGS checkpoint write')
    end if
    if(optimizer=='SD'.or.optimizer=='SRANGLE')then
      call sd_write(sd,iu,ok);call require(ok,'SD checkpoint write')
    end if
    close(iu)
    call replace_file(trim(ck)//'.tmp',trim(ck),ok);call require(ok,'checkpoint rank commit')
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    if(rank==0)then
      open(newunit=iu,file=trim(output_dir)//'/checkpoint_committed.tmp',status='replace')
      write(iu,*)generation+1,slot;close(iu)
      call replace_file(trim(output_dir)//'/checkpoint_committed.tmp',trim(output_dir)//'/checkpoint_committed.dat',ok)
      call require(ok,'checkpoint manifest commit')
    end if
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    if(generation>0)then
      write(previous_file,'(a,"/checkpoint_",i1,"_rank",i5.5,".dat")')trim(output_dir),previous,rank
      call remove_file(trim(previous_file))
    end if
    generation=generation+1
    call cpu_time(checkpoint_cpu1)
    if(rank==0)write(*,'(a,i0,a,es12.4,a,es12.4)')'CHECKPOINT_TIME generation=',generation, &
      ' cpu_s=',checkpoint_cpu1-checkpoint_cpu0,' wall_s=',MPI_WTIME()-checkpoint_wall0
  end subroutine
  subroutine restore_checkpoint()
    integer::iu,nr,expected_rng,v,nn,nranks,rr,xx,yy,npts,saved_history,saved_first,saved_cont
    integer::saved_base,saved_measure,saved_memory,saved_max,saved_pilot,saved_probe_samples
    real(dp)::saved_energy_tol,saved_guide,saved_probe_z,saved_probe_ess,saved_eta_min,saved_eta_max,saved_radius
    real(dp)::saved_sd_accel,saved_sd_eta_min,saved_sd_eta_max
    real(dp)::saved_gradient_tol
    logical::saved_gradient_stop,saved_pair_stop,migrate_pair_stop,saved_continuous_relay
    logical::saved_relay_scan,migrate_fixed_relay
    real(dp)::saved_relay_tol
    integer::saved_epoch_limit
    character(1)::saved_space
    character(8)::saved_optimizer
    logical::saved_span_only,saved_adaptive,migrate_sampling,saved_support,migrate_oracle,saved_line_search
    real(dp)::grid(max_points)
    character(1024)::ck
    inquire(file=trim(output_dir)//'/checkpoint_committed.dat',exist=exists)
    if(.not.exists)return
    open(newunit=iu,file=trim(output_dir)//'/checkpoint_committed.dat',status='old')
    read(iu,*)generation,slot;close(iu)
    write(ck,'(a,"/checkpoint_",i1,"_rank",i5.5,".dat")')trim(output_dir),slot,rank
    open(newunit=iu,file=trim(ck),status='old',iostat=ios);call require(ios==0,'missing committed checkpoint')
    read(iu,*)v,nn,nranks,rr,xx,yy,npts,saved_space,saved_optimizer,saved_history
    migrate_oracle=v<6.and.full_support
    call require(((v>=4.and.v<=12).or.v==14.or.v==15).and.saved_space==space.and. &
      (saved_optimizer==optimizer.or.(migrate_oracle.and.optimizer=='SR')).and.saved_history==history_size.and. &
      nn==n.and.nranks==nproc.and.rr==rank.and.xx==lx.and.yy==ly.and.npts==npoints, &
      'checkpoint lattice/rank count mismatch')
    read(iu,*)saved_span_only,saved_first,saved_cont
    migrate_pair_stop=v==11.and.gradient_energy_stop.and.saved_span_only
    call require(migrate_pair_stop.or.((saved_span_only.eqv.energy_span_only).and.saved_first==first_window.and. &
      saved_cont==continuation_window),'checkpoint stopping definition mismatch')
    read(iu,*)saved_energy_tol,saved_base,saved_measure,saved_memory
    saved_adaptive=.false.;saved_max=saved_base;saved_support=.false.
    saved_guide=guide_fraction;saved_pilot=pilot_samples
    if(v==5)read(iu,*)saved_adaptive,saved_max
    if(v>=6)read(iu,*)saved_adaptive,saved_max,saved_support,saved_guide,saved_pilot
    if(v>=8)then
      read(iu,*)saved_line_search,saved_probe_samples,saved_probe_z,saved_probe_ess,saved_eta_min,saved_eta_max,saved_radius
      call require((saved_line_search.eqv.line_search),'checkpoint line-search mode mismatch')
      if(line_search)call require(saved_probe_samples==probe_samples.and.saved_probe_z==probe_z.and. &
        saved_probe_ess==probe_min_ess.and.saved_eta_min==probe_eta_min.and.saved_eta_max==probe_eta_max.and. &
        saved_radius==probe_radius,'checkpoint line-search policy mismatch')
    end if
    if(v>=9)then
      read(iu,*)saved_sd_accel,saved_sd_eta_min,saved_sd_eta_max
      if(optimizer=='SD'.or.optimizer=='SRANGLE')call require(saved_sd_accel==sd_accel.and.saved_sd_eta_min==sd_eta_min.and. &
        saved_sd_eta_max==sd_eta_max,'checkpoint SD policy mismatch')
    end if
    saved_gradient_stop=.false.;saved_gradient_tol=gradient_tol
    if(v>=10)read(iu,*)saved_gradient_stop,saved_gradient_tol,gradient_max_abs
    call require((saved_gradient_stop.eqv.gradient_stop_only).and. &
      (migrate_pair_stop.or.saved_gradient_tol==gradient_tol),'checkpoint gradient stopping definition mismatch')
    saved_pair_stop=.false.
    if(v>=12)read(iu,*)saved_pair_stop,gradient_excess,energy_change,energy_change_limit,inherited_stop_window,inherited_stop_span
    saved_continuous_relay=.false.
    if(v>=14)read(iu,*)saved_continuous_relay
    saved_relay_scan=.false.;saved_relay_tol=relay_gradient_tol;saved_epoch_limit=max_epochs
    if(v>=15)read(iu,*)saved_relay_scan,saved_relay_tol,saved_epoch_limit
    call require(saved_relay_scan.eqv.gradient_relay_scan,'checkpoint bounded relay mode')
    if(gradient_relay_scan)call require(saved_relay_tol==relay_gradient_tol.and.saved_epoch_limit==max_epochs, &
      'checkpoint bounded relay settings')
    call require(saved_continuous_relay.eqv.continuous_gradient_relay,'checkpoint continuous sampling relay mismatch')
    call require(migrate_pair_stop.or.(saved_pair_stop.eqv.gradient_energy_stop),'checkpoint gradient-energy stopping mismatch')
    ! Explicit migration of the active fixed-64w runs to 32w -> 64w.
    ! The wavefunction, spin configurations, RNG and epoch number are retained.
    migrate_fixed_relay=v>=6.and.adaptive_samples.and..not.saved_adaptive.and. &
      saved_base==saved_max.and.saved_max==max_samples.and.saved_base==2*base_samples.and. &
      saved_measure==2*measure_samples.and.measure_samples==max_samples
    migrate_sampling=(v==4.and.adaptive_samples).or.migrate_oracle.or.migrate_fixed_relay
    if(v>=6)call require((saved_support.eqv.full_support).and.saved_guide==guide_fraction.and. &
      saved_pilot==pilot_samples,'checkpoint objective sampling mismatch')
    if(single_stop_mode)then
      call require(saved_energy_tol==energy_tol.and.(saved_measure==measure_samples.or.migrate_fixed_relay), &
        'checkpoint stopping tolerance mismatch')
      if(.not.migrate_sampling)call require(saved_base==base_samples.and.saved_max==max_samples.and. &
        (saved_adaptive.eqv.adaptive_samples),'checkpoint sampling schedule mismatch')
    end if
    read(iu,*)grid(:npoints);call require(maxval(abs(grid(:npoints)-j2_values(:npoints)))<1e-14_dp,'checkpoint coupling grid')
    if(v>=11)then
      read(iu,*)grid(:npoints)
      call require(maxval(abs(grid(:npoints)-j3_values(:npoints)))<1e-14_dp,'checkpoint J3 coupling grid')
    else
      call require(all(j3_values(:npoints)==0),'legacy checkpoint is restricted to J3=0')
    end if
    read(iu,*)ip,epoch,ns,nh,phase,completed_points,precision_level,refinement_epoch
    read(iu,*)last_e,last_se,last_ess,used_eta,used_step,hist
    if(v>=8)read(iu,*)previous_step_accepted,move_hist
    read(iu,*)theta;read(iu,*)spin;read(iu,*)nr
    call random_seed(size=expected_rng);call require(nr==expected_rng,'checkpoint RNG/compiler mismatch')
    allocate(rng(nr));read(iu,*)rng;call random_seed(put=rng);deallocate(rng)
    if(rank==0.and.saved_optimizer=='LBFGS')then
      call lbfgs_read(lbfgs,iu,ok);call require(ok,'L-BFGS checkpoint read')
      call require(lbfgs%memory==lbfgs_memory.and.saved_memory==lbfgs_memory,'checkpoint L-BFGS memory mismatch')
    end if
    if(optimizer=='SD'.or.optimizer=='SRANGLE')then
      call require(v>=9,'SD requires a version9 checkpoint')
      call sd_read(sd,iu,ok);call require(ok.and.sd%rate==used_eta,'SD checkpoint read')
    end if
    close(iu)
    if(migrate_pair_stop)then
      if(phase==1.and..not.(force_initial_measurement.and.ip==1))then
        inherited_stop_window=merge(saved_first,saved_cont,ip==1)
        inherited_stop_span=maxval(hist(:nh))-minval(hist(:nh))
      end if
      ! Keep the last energy/SE and all physical, RNG and SR state. Only
      ! shrink the stopping history; the next epoch can form a two-energy pair.
      if(nh>2)then
        hist(:2)=hist(nh-1:nh);move_hist(:2)=move_hist(nh-1:nh);nh=2
      end if
      hist(nh+1:)=0;move_hist(nh+1:)=0
      if(rank==0)write(*,'(a)')'MIGRATE_STOP_POLICY gradient+two energies; amplitudes/spins/RNG/SR state preserved'
    end if
    call require(ns<=max_samples.and.theta(1)==1,'checkpoint parameters')
    if(continuous_gradient_relay.or.gradient_relay_scan)then
      call require(ns==base_samples.or.ns==max_samples,'checkpoint two-stage sample count')
    else if(single_stop_mode.and..not.adaptive_samples)then
      call require(ns==base_samples,'checkpoint fixed sample count')
    end if
    if(migrate_oracle)phase=0
    if(migrate_sampling.and.phase==0)then
      ! Retain amplitudes, spin configurations, RNG and the next epoch number.
      ! Old fixed-batch energies and curvature pairs do not enter the new budget.
      ns=base_samples
      ! A point already near its plateau need not return to short sampling.
      if(migrate_fixed_relay)ns=next_sample_count(base_samples,max_samples,blocks,hist(:nh),energy_tol,last_se)
      nh=0;hist=0;move_hist=0;previous_step_accepted=.false.;call lbfgs_reset(lbfgs)
      if(rank==0)write(*,'(a,i0,a,i0,a,i0)')'MIGRATE_FIXED_TO_ADAPTIVE epoch=',epoch, &
        ' samples=',ns,' stride=',stride
    end if
    if(migrate_oracle.and.rank==0)write(*,'(a)')'MIGRATE_OBJECTIVE full-support sampler; optimizer='//trim(optimizer)
    if(v<7.and.phase==0)then
      nh=0;hist=0;call lbfgs_reset(lbfgs)
      if(rank==0)write(*,'(a)')'REAL64_ONLY_RESTART: preserved parameters/spins/RNG; reset energy window'
    end if
    if(v<8.and.line_search)then
      nh=0;hist=0;move_hist=0;previous_step_accepted=.false.
      phase=0;used_eta=min(probe_eta_max,max(probe_eta_min,used_eta))
      if(rank==0)write(*,'(a)')'SR_LINE_SEARCH_RESTART: preserved parameters/spins/RNG; reset energy window'
    end if
    if(space=='B')call require(all(pack(theta,.not.ab)==0),'B checkpoint support')
    if(rank==0)write(*,'(a,i0,a,i0)')'RESUME point=',ip,' epoch=',epoch
  end subroutine
end program
