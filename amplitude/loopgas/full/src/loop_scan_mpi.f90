program loop_opt_mpi
  use mpi
  use bvmc_precision, only: dp,i8
  use rvb_input, only: initial_cover,get_exchanges,seed_chain
  use rvb_core, only: loop_state,initialize,advance,measure,configuration
  use rvb_lbfgs, only: lbfgs_state_t,lbfgs_init,lbfgs_propose,lbfgs_reset,lbfgs_read,lbfgs_write
  use loop_gradient
  use optimization_guards
  use torus_spin_bits, only: paired_word_products, single_word_products, periodic_bond_neighbors
  use iso_c_binding, only: c_char,c_int,c_null_char
  use ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
  implicit none
  interface
    function atomic_rename(old_name,new_name) bind(C,name='rename') result(status)
      import :: c_char,c_int
      character(kind=c_char),intent(in) :: old_name(*),new_name(*)
      integer(c_int) :: status
    end function
  end interface
  character(512) :: config,amplitude_file,output_dir
  character(12) :: task='train'
  integer :: lx,ly,seed,burn=1200,worms=8,extent=4,low=5000,high=10000
  integer :: max_epochs=0,min_updates=5,sampling_level=1,bins=64,steps=1000,rank,ranks,ierr,n,np,u,ios,i
  real(dp) :: j2,j3=0._dp,eta=.6_dp,relative_step=.02_dp,gradient_tol=5.e-4_dp,guide_floor=.004_dp
  real(dp) :: slice_seconds=0
  logical :: perturb=.true.
  integer,parameter :: row_size=640
  character(*),parameter :: epoch_header='epoch,samples,weight,weight_se,E_site,E_se,max_abs_g,max_excess,step_norm,seconds,'// &
    'median_sigma_G,max_sigma_G,last_delta_E,previous_delta_E,updates,stage_high,grad_stop_rule'
  type fit_journal
    type(high_history) :: history
    real(dp),allocatable :: amplitudes(:),gradient(:),gradient_se(:)
    character(row_size),allocatable :: rows(:)
    character(40) :: terminal='running'
  end type
  character(*),parameter :: checkpoint_format='LOOP_OPT_CHECKPOINT_V4'
  namelist /job/ task,lx,ly,j2,j3,amplitude_file,output_dir,seed,burn,worms,extent,low,high, &
                 max_epochs,min_updates,bins,steps,eta,relative_step,gradient_tol,guide_floor,perturb,slice_seconds,sampling_level
  type(block_layout) :: layout
  integer,allocatable :: ei(:),ej(:),cover(:)
  real(dp),allocatable :: js(:),x(:),a(:,:)
  call MPI_Init(ierr);call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr);call MPI_Comm_size(MPI_COMM_WORLD,ranks,ierr)
  call get_command_argument(1,config)
  open(newunit=u,file=trim(config),status='old',action='read');read(u,nml=job);close(u)
  n=lx*ly;np=n*(n-1)/2
  if(ranks<2.or.min(lx,ly)<2.or.mod(n,2)/=0)error stop 'invalid run shape'
  allocate(x(np),a(n,n),cover(n))
  if(rank==0)then
    open(newunit=u,file=trim(amplitude_file),status='old',action='read');read(u,*)i
    if(i/=n)error stop 'input amplitude belongs to a different cluster'
    read(u,*,iostat=ios)x;close(u)
    if(ios/=0.or..not.all(ieee_is_finite(x)))error stop 'invalid independent amplitudes'
  end if
  call MPI_Bcast(x,np,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call make_layout(layout,lx,ly,extent)
  call get_exchanges('',lx,ly,1._dp,1._dp,j2,j3,ei,ej,js)
  select case(task)
  case('train'); call optimize()
  case('measure'); call independent()
  case('spectrum'); call independent_spectrum()
  case('benchmark'); call benchmark()
  case default;error stop 'unknown job type'
  end select
  call MPI_Finalize(ierr)

contains

  subroutine write_amplitude(path,theta)
    character(*),intent(in)::path
    real(dp),intent(in)::theta(:)
    integer::unit
    open(newunit=unit,file=path,status='replace')
    write(unit,'(i0)')n
    write(unit,'(es26.17e3)')theta
    close(unit)
  end subroutine

  ! Read the production batch size between slices. Only rank zero controls
  ! the schedule and broadcasts the next per-rank count before sampling.
  subroutine read_sample_budget()
    character(1024)::path
    integer(i8)::total
    integer::unit
    logical::exists
    path=trim(output_dir)//'/gradient_batch_samples.txt'
    inquire(file=path,exist=exists)
    if(.not.exists)return
    open(newunit=unit,file=path,status='old',action='read')
    read(unit,*) total
    close(unit)
    if(total<1)error stop 'invalid gradient batch sample count'
    high=int((total+ranks-1)/ranks)
    low=min(low,high)
  end subroutine

  ! Save the next parameters, limited-memory curvature pairs, and the pooled
  ! mean together with its number of samples per rank.
  subroutine save_progress(opt,ns,draws,updates,pooled_samples,best_epoch,best,pool,journal)
    type(fit_journal),intent(in)::journal
    type(lbfgs_state_t),intent(in)::opt
    integer,intent(in)::ns,draws,updates,best_epoch
    integer(i8),intent(in)::pooled_samples
    real(dp),intent(in)::best,pool(:,:)
    integer::f,k,rc
    logical::ok
    character(1024)::path
    path=trim(output_dir)//'/checkpoint'
    open(newunit=f,file=trim(path)//'.tmp',status='replace')
    write(f,'(a)')checkpoint_format
    write(f,*) n,ranks,seed,j2,low,high,gradient_tol,lx,ly,j3,sampling_level,guide_floor,min_updates,burn,worms, &
               extent,eta,relative_step
    write(f,'(5(i0,1x),es26.17e3)') ns,draws,updates,pooled_samples,best_epoch,best
    write(f,'(*(es26.17e3,1x))')x
    call lbfgs_write(opt,f,ok)
    if(.not.ok)error stop 'cannot save L-BFGS history'
    if(pooled_samples>0)then
      do k=1,ranks
        write(f,'(*(es26.17e3,1x))')pool(:,k)
      end do
    end if
    write(f,*) journal%history%count,journal%history%previous_energy,journal%history%previous_delta
    write(f,'(a)')trim(journal%terminal)
    write(f,'(*(es26.17e3,1x))')journal%amplitudes
    write(f,'(*(es26.17e3,1x))')journal%gradient
    write(f,'(*(es26.17e3,1x))')journal%gradient_se
    do k=1,draws
      write(f,'(a)')trim(journal%rows(k))
    enddo
    close(f)
    rc=atomic_rename(trim(path)//'.tmp'//c_null_char,trim(path)//c_null_char)
    if(rc/=0)error stop 'cannot publish optimizer checkpoint'
  end subroutine

  subroutine load_progress(opt,ns,draws,updates,pooled_samples,best_epoch,best,pool,journal)
    type(fit_journal),intent(inout)::journal
    type(lbfgs_state_t),intent(inout)::opt
    integer,intent(out)::ns,draws,updates,best_epoch
    integer(i8),intent(out)::pooled_samples
    real(dp),intent(out)::best,pool(:,:)
    integer::f,k,n0,r0,seed0,low0,high0,lx0,ly0,level0,minimum0,burn0,worms0,extent0
    real(dp)::j0,j30,tol0,floor0,eta0,relative0
    character(80)::saved_best,tag
    logical::ok
    open(newunit=f,file=trim(output_dir)//'/checkpoint',status='old',action='read')
    read(f,'(a)')tag
    if(trim(tag)/=checkpoint_format)error stop 'incompatible checkpoint; start this campaign from a bare amplitude'
    read(f,*) n0,r0,seed0,j0,low0,high0,tol0,lx0,ly0,j30,level0,floor0,minimum0,burn0,worms0,extent0,eta0,relative0
    if(n0/=n.or.r0/=ranks.or.seed0/=seed.or.j0/=j2.or.j30/=j3.or.lx0/=lx.or.ly0/=ly.or.tol0/=gradient_tol.or. &
       level0/=sampling_level.or.floor0/=guide_floor.or.minimum0/=min_updates.or.low0/=low.or.high0/=high.or. &
       burn0/=burn.or.worms0/=worms.or.extent0/=extent.or.eta0/=eta.or.relative0/=relative_step) &
       error stop 'optimizer checkpoint and input disagree'
    read(f,*) ns,draws,updates,pooled_samples,best_epoch,saved_best
    if(ns/=low.and.ns/=high)error stop 'invalid saved sampling stage'
    if(best_epoch==0)then
      best=0
    else
      read(saved_best,*) best
    end if
    read(f,*) x
    call lbfgs_read(opt,f,ok)
    if(.not.ok)error stop 'cannot restore L-BFGS history'
    if(pooled_samples>0)then
      do k=1,ranks
        read(f,*)pool(:,k)
      end do
    end if
    read(f,*) journal%history%count,journal%history%previous_energy,journal%history%previous_delta
    read(f,'(a)')journal%terminal
    read(f,*) journal%amplitudes
    read(f,*) journal%gradient
    read(f,*) journal%gradient_se
    if(allocated(journal%rows))deallocate(journal%rows)
    allocate(journal%rows(draws))
    do k=1,draws
      read(f,'(a)')journal%rows(k)
    enddo
    close(f)
  end subroutine

  subroutine publish_file(path)
    character(*),intent(in)::path
    if(atomic_rename(trim(path)//'.tmp'//c_null_char,trim(path)//c_null_char)/=0)error stop 'cannot publish optimizer output'
  end subroutine

  ! Rebuildable views of the atomic checkpoint. A crash can interrupt any of
  ! these renames, and a restart always republishes all views from one journal.
  subroutine publish_fit(journal)
    type(fit_journal),intent(in)::journal
    character(1024)::path
    integer::f,k
    path=trim(output_dir)//'/epochs.csv'
    open(newunit=f,file=trim(path)//'.tmp',status='replace')
    write(f,'(a)')epoch_header
    do k=1,size(journal%rows)
      write(f,'(a)')trim(journal%rows(k))
    enddo
    close(f);call publish_file(path)
    path=trim(output_dir)//'/amplitudes.dat'
    call write_amplitude(trim(path)//'.tmp',journal%amplitudes)
    call publish_file(path)
    path=trim(output_dir)//'/gradient.dat'
    open(newunit=f,file=trim(path)//'.tmp',status='replace')
    do k=1,np
      write(f,'(2es24.15e3)')journal%gradient(k),journal%gradient_se(k)
    enddo
    close(f);call publish_file(path)
  end subroutine

  subroutine equilibrate(state,kernel,rng)
    type(loop_state),intent(out)::state
    real(dp),intent(in)::kernel(:,:)
    integer,intent(in)::rng
    integer::k
    call seed_chain(rng)
    call initial_cover('',kernel,cover)
    call initialize(state,kernel,cover,layout%groups,8)
    do k=1,burn
      call advance(state,worms)
    end do
  end subroutine

  subroutine sample_gradient(ns,rng,chains)
    integer,intent(in)::ns,rng
    real(dp),intent(out)::chains(:,:)
    type(loop_state)::state
    real(dp)::guide(n,n),obs(2+2*np),dw(np),w,e,minimum
    integer::i,j,k,spin(n),partner(n,2)
    call to_matrix(x,a)
    minimum=guide_floor*maxval(abs(x))
    do i=1,n
      guide(i,i)=0
      do j=i+1,n
        guide(i,j)=max(abs(a(i,j)),minimum)
        guide(j,i)=-guide(i,j)
      end do
    end do
    call equilibrate(state,guide,rng+rank)
    obs=0
    do k=1,ns
      call advance(state,worms)
      call configuration(state,spin,partner)
      call observation(layout,spin,partner,a,guide,w,dw)
      e=.75_dp*sum(js*spin(ei)*spin(ej))/n
      obs(1)=obs(1)+w;obs(2)=obs(2)+w*e
      obs(3:2+np)=obs(3:2+np)+dw
      obs(3+np:)=obs(3+np:)+dw*e
    end do
    obs=obs/ns
    call MPI_Gather(obs,size(obs),MPI_DOUBLE_PRECISION,chains,size(obs),MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  end subroutine

  ! Every rank is an independent Markov chain of the same length. Delete
  ! whole chains jointly from the signed numerator, denominator and their derivatives.
  subroutine statistics(ch,w,ws,e,es,g,gs,ok)
    real(dp),intent(in)::ch(:,:)
    real(dp),intent(out)::w,ws,e,es,g(:),gs(:)
    logical,intent(out)::ok
    real(dp)::total(2+2*np),v(2+2*np),loo(np,ranks),el(ranks),avg(np),scale
    integer::k
    total=sum(ch,dim=2);w=total(1)/ranks
    ws=sqrt(sum((ch(1,:)-w)**2)/(real(ranks,dp)*(ranks-1)))
    ok=w>4*ws.and.minval(total(1)-ch(1,:))>0
    if(.not.ok)then
      e=ieee_value(0._dp,ieee_quiet_nan);es=e;g=0;gs=0
      return
    end if
    e=total(2)/total(1)
    g=(total(3+np:)-e*total(3:2+np))/total(1)
    do k=1,ranks
      v=total-ch(:,k);el(k)=v(2)/v(1)
      loo(:,k)=(v(3+np:)-el(k)*v(3:2+np))/v(1)
    end do
    scale=(ranks-1._dp)/ranks
    avg=sum(loo,dim=2)/ranks
    gs=0
    do k=1,ranks
      gs=gs+(loo(:,k)-avg)**2
    end do
    gs=sqrt(scale*gs)
    es=sqrt(scale*sum((el-sum(el)/ranks)**2))
  end subroutine

  subroutine optimize()
    type(lbfgs_state_t)::opt
    type(fit_journal)::journal
    real(dp),allocatable::chains(:,:),pool(:,:),g(:),gs(:),delta(:),noise(:)
    real(dp)::w,ws,e,es,gmax,excess,best,cap,anchor,t0,slice_start,med,mx,d1,d2,nan_value
    integer::epoch,ns,next_ns,best_epoch,updates,action,rng,f
    integer(i8)::pooled_samples,draws_in_estimate
    logical::active(np),ok,valid,passed,restored,more,high_stage,noisy
    character(40)::reason,rule
    character(row_size)::row
    character(1024)::path
    allocate(chains(2+2*np,ranks),pool(2+2*np,ranks),g(np),gs(np),delta(np),noise(np))
    active=.true.;active(1)=.false.;updates=0;best_epoch=0;best=0
    epoch=0;pooled_samples=0;action=0;reason='running'
    min_updates=max(5,min_updates)
    gradient_tol=min(gradient_tol,merge(3.e-4_dp,5.e-4_dp,sampling_level==3))
    if(max_epochs<0.or.slice_seconds<0.or.sampling_level<1.or.sampling_level>3.or.gradient_tol<=0) &
      error stop 'invalid optimizer policy'
    if(rank==0)then
      call read_sample_budget()
      if(low<=0.or.high<low)error stop 'invalid sampling tiers'
      ns=low
      allocate(journal%rows(0),journal%amplitudes(np),journal%gradient(np),journal%gradient_se(np))
      journal%gradient=0;journal%gradient_se=0
      call lbfgs_init(opt,active,ok,10)
      if(.not.ok)error stop 'L-BFGS initialization'
      inquire(file=trim(output_dir)//'/checkpoint',exist=restored)
      if(restored)then
        call load_progress(opt,ns,epoch,updates,pooled_samples,best_epoch,best,pool,journal)
        if(journal%terminal/='running')then
          action=1;reason=journal%terminal
        endif
      else
        anchor=x(1)
        if(abs(anchor)<1.e-10_dp*maxval(abs(x)))error stop 'nearest-neighbor normalization singular'
        x=x/anchor
        if(perturb.and.count(abs(x)<1.e-12_dp)>n)then
          call seed_chain(seed+80000);call random_number(noise)
          noise=noise-.5_dp;noise(1)=0
          x=x+.001_dp*norm2(x)*noise/norm2(noise)
        end if
        journal%amplitudes=x
      endif
      call publish_fit(journal)
      write(*,'(a,i0,a,i0)')'GRADIENT_BATCH samples=',int(ns,i8)*ranks,', after epoch=',epoch
    end if
    call MPI_Bcast(action,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_Bcast(epoch,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_Bcast(ns,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    slice_start=MPI_Wtime()
    nan_value=ieee_value(0._dp,ieee_quiet_nan)
    do while(action==0)
      epoch=epoch+1
      call MPI_Bcast(x,np,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      t0=MPI_Wtime()
      rng=int(modulo(int(seed,i8)+8192_i8*epoch,2147483000_i8))
      call sample_gradient(ns,rng,chains)
      if(rank==0)then
        pooled_samples=pooled_samples+ns
        if(pooled_samples==ns)then
          pool=chains
        else
          pool=pool+(chains-pool)*(real(ns,dp)/real(pooled_samples,dp))
        end if
        draws_in_estimate=pooled_samples*ranks
        call statistics(pool,w,ws,e,es,g,gs,valid)
        next_ns=ns;delta=0;more=.false.;high_stage=ns==high
        gmax=nan_value;excess=nan_value;med=nan_value;mx=nan_value;d1=nan_value;d2=nan_value
        rule='unresolved_sign'
        if(valid)then
          gmax=maxval(abs(g),mask=active);excess=max(0._dp,maxval(abs(g)-gs,mask=active))
          med=median_value(pack(gs,active));mx=maxval(gs,mask=active);noisy=.not.noise_within_cap(med,mx)
          call assess_stop(journal%history,high_stage,sampling_level,updates,min_updates,e,med,mx,excess,gradient_tol,d1,d2,rule)
          passed=rule/='continue'
          if(passed.or.best_epoch==0.or.e+2*es<best)then
            best=e+2*es;best_epoch=epoch
            journal%amplitudes=x;journal%gradient=g;journal%gradient_se=gs
          end if
          if(passed)then
            reason='gradient_threshold';action=1
          else if(.not.high_stage.and.(noisy.or. &
                       ((excess<gradient_tol.or.epoch>=8).and.updates>=2)))then
            next_ns=high;call lbfgs_reset(opt);rule='raise_sampling'
          else if(high_stage.and.noisy.and. &
                  (maxval(abs(g)-4*gs,mask=active)<gradient_tol.or.excess<5.e-4_dp))then
            more=.true.;rule='pool_noise'
          else if(max_epochs==0.or.epoch<max_epochs)then
            cap=relative_step*norm2(x)
            call lbfgs_propose(opt,x,g,eta,cap,delta,ok)
            if(.not.ok)error stop 'L-BFGS step failed'
            if(effective_update(x,delta))then
              call remember_update(journal%history,high_stage,e)
              x=x+delta;updates=updates+1;rule='update'
            else
              delta=0;more=.true.;rule='pool_zero_step'
            endif
          end if
        else if(.not.high_stage)then
          next_ns=high;call lbfgs_reset(opt);rule='raise_sign'
        else
          more=.true.;rule='pool_sign'
        end if
        if(.not.more)pooled_samples=0
        write(row,'(i0,",",i0,12(",",es20.11e3),2(",",i0),",",a)')epoch,draws_in_estimate, &
          w,ws,e,es,gmax,excess,norm2(delta),MPI_Wtime()-t0,med,mx,d1,d2,updates,merge(1,0,high_stage),trim(rule)
        journal%rows=[journal%rows,row]
        if(action==0.and.max_epochs>0.and.epoch>=max_epochs)then
          reason='epoch_limit';action=1
        end if
        if(action==0.and.slice_seconds>0.and.MPI_Wtime()-slice_start>=slice_seconds)then
          reason='time_checkpoint';action=2
        end if
        if(action==1)journal%terminal=reason
        call save_progress(opt,next_ns,epoch,updates,pooled_samples,best_epoch,best,pool,journal)
        call publish_fit(journal)
      end if
      call MPI_Bcast(action,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_Bcast(next_ns,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      ns=next_ns
    end do
    if(rank==0)then
      if(action==2)then
        path=trim(output_dir)//'/progress.txt'
      else
        path=trim(output_dir)//'/stop.txt'
      end if
      open(newunit=f,file=trim(path)//'.tmp',status='replace')
      write(f,'(a,3(1x,i0))')trim(reason),epoch,best_epoch,updates
      close(f);call publish_file(path)
    end if
  end subroutine

  ! The signed block weight conditions on the coloring. Accumulate all
  ! translation-averaged Ising correlations before Fourier transforming once per chain.
  subroutine independent_spectrum()
    type(loop_state)::state
    integer::spin(n),partner(n,2),k,site,dx,dy,d,qx,qy,q,chain,unit
    integer(i8)::bits,last_column,word_mask
    integer::sites_per_word,x_neighbor(n),y_neighbor(n)
    real(dp)::w,we,angle,contribution(n),corr(n),basis(n,n),obs(3*n+2),bychain(3*n+2,ranks),t0
    character(1024)::dest
    if (guide_floor/=0._dp) error stop 'set guide_floor=0 for independent spectrum'
    if (steps<=0) error stop 'independent spectrum needs positive steps'
    call periodic_bond_neighbors(lx,ly,x_neighbor,y_neighbor)
    sites_per_word=n
    if(n>bit_size(bits))then
      if(mod(ly,2)/=0.or.n/2>bit_size(bits))error stop 'two-word spectrum requires two equal sets of up to 64 sites'
      sites_per_word=n/2
    end if
    word_mask=maskr(sites_per_word,kind=i8)
    last_column=0_i8
    do site=lx,sites_per_word,lx
      last_column=ibset(last_column,site-1)
    end do
    do qy=0,ly-1
      do qx=0,lx-1
        q=1+qx+lx*qy
        do dy=0,ly-1
          do dx=0,lx-1
            d=1+dx+lx*dy
            angle=2*acos(-1._dp)*(real(qx*dx,dp)/lx+real(qy*dy,dp)/ly)
            basis(q,d)=(.75_dp/n)*cos(angle)
          end do
        end do
      end do
    end do
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    t0=MPI_Wtime()
    call to_matrix(x,a)
    call equilibrate(state,a,seed+rank)
    obs=0;corr=0
    do k=1,steps
      call advance(state,worms)
      call measure(state,'block',ei,ej,js,w,we)
      call configuration(state,spin,partner)
      if(n>bit_size(bits))then
        call paired_word_products(spin,lx,ly,last_column,word_mask,contribution)
      else
        call single_word_products(spin,lx,ly,last_column,contribution)
      end if
      corr=corr+w*contribution
      ! Fixed-color spin products permit the same exact block averaging used by E and S.
      ! Store local bonds by origin for a joint jackknife of any dimer order parameter.
      obs(3+n:2+2*n)=obs(3+n:2+2*n)+(.75_dp*w)*spin*spin(x_neighbor)
      obs(3+2*n:2+3*n)=obs(3+2*n:2+3*n)+(.75_dp*w)*spin*spin(y_neighbor)
      obs(1)=obs(1)+w;obs(2)=obs(2)+we
    end do
    obs(3:2+n)=matmul(basis,corr)
    obs=obs/steps
    call MPI_Gather(obs,size(obs),MPI_DOUBLE_PRECISION,bychain,size(obs),MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    if(rank==0)then
      dest=trim(output_dir)//'/chains.dat'
      open(newunit=unit,file=trim(dest)//'.tmp',status='replace')
      write(unit,'(3(i0,1x),es24.16)')ranks,lx,ly,MPI_Wtime()-t0
      do chain=1,ranks
        write(unit,'(i0,1x,*(es24.15e3,1x))')steps,bychain(:,chain)
      end do
      close(unit)
      if(atomic_rename(trim(dest)//'.tmp'//c_null_char,trim(dest)//c_null_char)/=0)error stop 'write chains'
      print '(a,i0,a,f9.2)','INDEPENDENT samples=',int(steps,i8)*ranks,' seconds=',MPI_Wtime()-t0
    end if
  end subroutine

  ! Keep the wavefunction fixed and pool equal-length pieces of each MPI chain.
  ! Whole-chain delete-one errors include the signed numerator/denominator covariance.
  subroutine benchmark()
    real(dp),allocatable::chains(:,:),pool(:,:),g(:),gs(:)
    real(dp)::started,batch_start,batch_seconds,elapsed,remaining,w,ws,e,es,gmax,excess
    integer::ns,chunk,ib,unit,grad_unit,k,rng
    integer(i8)::draws,one_billion
    logical::valid,publish
    allocate(chains(2+2*np,ranks),pool(2+2*np,ranks),g(np),gs(np))
    one_billion=(1000000000_i8+ranks-1)/ranks
    chunk=low;ns=chunk;draws=0;ib=0;pool=0
    if(rank==0)then
      open(newunit=unit,file=trim(output_dir)//'/timed.csv',status='replace')
      write(*,'(a,i0,a,f12.6,a,f8.4)')'LOOP_BENCH unique bonds=',size(js),' sum_J=',sum(js),' J3=',j3
      write(unit,'(a)')'samples,batch_samples,batch_seconds,elapsed_seconds,weight,weight_se,'// &
                      'E_site,E_se,max_abs_g,max_excess,resolved'
      flush(unit)
    end if
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    started=MPI_Wtime()
    do while(ns>0)
      ib=ib+1;rng=int(modulo(int(seed,i8)+8192_i8*ib,2147483000_i8))
      batch_start=MPI_Wtime()
      call sample_gradient(ns,rng,chains)
      if(rank==0)then
        batch_seconds=MPI_Wtime()-batch_start
        draws=draws+ns
        pool=pool+(chains-pool)*(real(ns,dp)/real(draws,dp))
        call statistics(pool,w,ws,e,es,g,gs,valid)
        gmax=ieee_value(0._dp,ieee_quiet_nan);excess=gmax
        if(valid)then
          gmax=maxval(abs(g(2:)))
          excess=max(0._dp,maxval(abs(g(2:))-gs(2:)))
        end if
        elapsed=MPI_Wtime()-started
        write(unit,'(i0,",",i0,8(",",es20.11e3),",",l1)')draws*ranks,int(ns,i8)*ranks, &
          batch_seconds,elapsed,w,ws,e,es,gmax,excess,valid
        flush(unit)
        publish=ib==1.or.draws==one_billion.or.mod(ib,16)==0
        if(publish)then
          write(*,'(a,i0,a,f10.3,a,es12.4,a,l1)')'LOOP_BENCH samples=',draws*ranks, &
            ' seconds=',elapsed,' signed_weight=',w,' resolved=',valid
          flush(6)
        end if
        remaining=slice_seconds-elapsed
        ns=int(max(0._dp,min(real(chunk,dp),remaining*ns/max(batch_seconds,1.e-3_dp))))
        if(ns<max(4,chunk/20))ns=0
        if(draws<one_billion)ns=int(min(int(ns,i8),one_billion-draws))
        if(valid.and.(publish.or.ns==0))then
          open(newunit=grad_unit,file=trim(output_dir)//'/gradient.csv',status='replace')
          write(grad_unit,'(a)')'parameter,G,SE'
          do k=2,np
            write(grad_unit,'(i0,2(",",es24.15e3))')k,g(k),gs(k)
          end do
          close(grad_unit)
        end if
      end if
      call MPI_Bcast(ns,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    end do
    if(rank==0)close(unit)
  end subroutine

  ! Final and comparison measurements use the unmodified supplied estimators
  ! at the original |W|, with fresh independent seeds and no optimizer guide.
  subroutine independent()
    type(loop_state)::state
    integer::k,ib,chain,unit
    real(dp)::binmean(4),bychain(4,ranks),v(4)
    call to_matrix(x,a)
    call equilibrate(state,a,seed+rank)
    if(rank==0)then
      open(newunit=unit,file=trim(output_dir)//'/bins.tmp',status='replace')
      write(unit,'(a)')'chain,bin,n,s_raw,se_raw,s_block,se_block'
    end if
    do ib=1,bins
      binmean=0
      do k=1,steps
        call advance(state,worms)
        call measure(state,'raw',ei,ej,js,v(1),v(2))
        call measure(state,'block',ei,ej,js,v(3),v(4))
        binmean=binmean+v
      end do
      binmean=binmean/steps
      call MPI_Gather(binmean,4,MPI_DOUBLE_PRECISION,bychain,4,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      if(rank==0)then
        do chain=1,ranks
          write(unit,'(i0,",",i0,",",i0,4(",",es24.15e3))')chain,ib,steps,bychain(:,chain)
        end do
      end if
    end do
    if(rank==0) close(unit)
  end subroutine
end program
