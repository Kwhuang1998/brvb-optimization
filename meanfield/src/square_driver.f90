module square_driver
  use square_io
  use square_parallel
!$ use omp_lib, only: omp_get_max_threads
  implicit none
contains
  subroutine run_driver(forced_family)
    integer,intent(in)::forced_family
    character(len=256)::input_file='input.nml',prefix='out/scan',checkpoint=''
    character(len=16)::mode='scan'
    integer::L=36,nx=17,ny=17,nstarts=8,nanchors=5,n_anchor_seeds=2, &
      row_sweeps=2,neighbor_sweeps=2,grid_restarts=1,reanneal_period=17,reanneal_steps=250
    real(dp)::j2_min=0.0_dp,j2_max=0.8_dp,j3_min=0.0_dp,j3_max=0.8_dp,mesh_shift=0.0_dp
    real(dp)::anchor_j2(8)=[0.10_dp,0.75_dp,0.60_dp,0.30_dp,0.40_dp,0.0_dp,0.0_dp,0.0_dp]
    real(dp)::anchor_j3(8)=[0.05_dp,0.05_dp,0.20_dp,0.55_dp,0.20_dp,0.0_dp,0.0_dp,0.0_dp]
    integer(int64)::seed=20260908_int64
    integer::sa_steps=1200,maxiter=250,nrho=3,family=0
    real(dp)::rho(6)=[100.0_dp,1000.0_dp,10000.0_dp,0.0_dp,0.0_dp,0.0_dp]
    real(dp)::amp_max=12.0_dp,gtol=1.e-5_dp,number_tol=1.e-8_dp,sa_t0=0.06_dp,sa_tf=0.0002_dp,sa_step=0.30_dp
    logical::exact_polish=.true.,signed_amplitudes=.false.
    namelist /run/ mode,prefix,checkpoint,L,nx,ny,j2_min,j2_max,j3_min,j3_max,mesh_shift,seed, &
      family,nstarts,nanchors,anchor_j2,anchor_j3,n_anchor_seeds,row_sweeps,neighbor_sweeps,grid_restarts, &
      reanneal_period,reanneal_steps,sa_steps,maxiter,nrho,rho,amp_max,gtol,number_tol,sa_t0,sa_tf,sa_step, &
      exact_polish,signed_amplitudes
    type(settings_t)::opt,shortopt
    type(mesh_t)::g
    type(result_t),allocatable::db(:,:,:),old(:,:,:),ad(:,:,:),anchors(:,:),startdb(:,:,:)
    type(result_t)::r,best,prev,rr
    type(rng_t)::rng
    real(dp),allocatable::js2(:),js3(:)
    real(dp)::x(nv),dist(8),oldshift,eimprove,delta_e
    integer::u,ios,i,j,f,s,ia,p,ii,jj,idir,order(8),nn,k,nfail,oldL,unitlog,nthreads
    logical::mask(4),have_checkpoint,ok
    character(len=512)::msg
    call parallel_init()
    nthreads=1
!$  nthreads=omp_get_max_threads()
    if(is_root())write(*,'(A,I0,A,I0)')'MPI ranks=',world_size,' OpenMP threads/rank=',nthreads
    if(command_argument_count()>=1)call get_command_argument(1,input_file)
    open(newunit=u,file=trim(input_file),status='old',iostat=ios)
    if(ios/=0)error stop 'Usage: executable path/to/input.nml'
    read(u,nml=run,iostat=ios,iomsg=msg);close(u)
    if(ios/=0)then;write(*,*)trim(msg);error stop 'Invalid namelist /run/' ;end if
    if(forced_family>0)family=forced_family
    if(family<0.or.family>4)error stop 'family must be 0 (all) or 1..4'
    mask=.true.;if(family>0)then;mask=.false.;mask(family)=.true.;end if
    if(min(j2_min,j3_min)<0.or.j2_max<j2_min.or.j3_max<j3_min)error stop 'Invalid AF coupling interval'
    if(nx<1.or.ny<1.or.nstarts<1.or.nanchors<1.or.nanchors>8)error stop 'Invalid counts'
    if(nrho<1.or.nrho>6.or.any(rho(1:max(1,min(6,nrho)))<=0))error stop 'Invalid rho ladder'
    if(sa_t0<=0.or.sa_tf<=0.or.gtol<=0.or.amp_max<=0)error stop 'Invalid optimization tolerances'
    if(row_sweeps<1.or.neighbor_sweeps<0.or.grid_restarts<0)error stop 'Invalid sweep counts'
    if(n_anchor_seeds<1.or.n_anchor_seeds>nanchors)error stop 'Invalid n_anchor_seeds'
    opt%amp_max=amp_max;opt%gtol=gtol;opt%number_tol=number_tol;opt%rho=rho;opt%nr=nrho
    opt%sa_t0=sa_t0;opt%sa_tf=sa_tf;opt%sa_step=sa_step;opt%maxiter=maxiter;opt%sa_steps=sa_steps
    opt%exact_polish=exact_polish;opt%signed_amplitudes=signed_amplitudes
    shortopt=opt;shortopt%sa_steps=reanneal_steps
    call make_mesh(g,L,mesh_shift)
    ! Persist the actual, default-expanded input, including random seed and conventions.
    if(is_root())then
    open(newunit=u,file=trim(prefix)//'_settings.nml',status='replace',iostat=ios)
    if(ios/=0)error stop 'Cannot create output files. Run mkdir -p out (or requested parent).'
    write(u,nml=run);close(u)
    write(*,'(A,A,A,I0,A,I0,A,L1)')'mode=',trim(mode),' L=',L,' active families=',count(mask),' exact polish=',exact_polish
    end if
    have_checkpoint=trim(mode)=='refine'
    if(have_checkpoint)then
      if(len_trim(checkpoint)==0)error stop 'refine mode needs checkpoint'
      call load_state(trim(checkpoint),startdb,js2,js3,oldL,oldshift,opt)
      nx=size(js2);ny=size(js3);allocate(db(4,nx,ny));db=result_t()
      ! Explicit first reevaluation prevents stale energies from entering comparisons.
      !$omp parallel do collapse(3) schedule(dynamic,1) private(f,i,j,x,r)
      do j=1,ny
        do i=1,nx
          do f=1,4
            if(.not.mask(f))cycle
            if(.not.owns_task(f-1+4*(i-1+nx*(j-1))))cycle
            x=startdb(f,i,j)%x
            if(startdb(f,i,j)%status<0)cycle
            call polish(g,f,js2(i),js3(j),x,opt,r,.false.)
            db(f,i,j)=r
          end do
        end do
      end do
      !$omp end parallel do
      call sync_results(db)
    else
      if(trim(mode)=='point')then
        nx=1;ny=1;j2_max=j2_min;j3_max=j3_min;nanchors=1
        anchor_j2(1)=j2_min;anchor_j3(1)=j3_min
      else if(trim(mode)/='scan')then
        error stop 'mode must be point, scan or refine'
      end if
      allocate(js2(nx),js3(ny),db(4,nx,ny));db=result_t()
      do i=1,nx;js2(i)=j2_min+(j2_max-j2_min)*real(i-1,dp)/max(1,nx-1);end do
      do j=1,ny;js3(j)=j3_min+(j3_max-j3_min)*real(j-1,dp)/max(1,ny-1);end do
    end if
    allocate(old(4,nx,ny),anchors(4,nanchors));anchors=result_t()
    if(.not.have_checkpoint)then
      allocate(ad(4,nanchors,nstarts));ad=result_t()
      !$omp parallel do collapse(3) schedule(dynamic,1) private(f,ia,s,rng,x,r)
      do s=1,nstarts
        do ia=1,nanchors
          do f=1,4
            if(.not.mask(f))cycle
            if(.not.owns_task(f-1+4*(ia-1+nanchors*(s-1))))cycle
            call init_rng(rng,seed+1000003_int64*f+10007_int64*ia+101_int64*s)
            call seed_x(f,anchor_j2(ia),anchor_j3(ia),s,rng,x,opt)
            call anneal(g,f,anchor_j2(ia),anchor_j3(ia),x,opt,rng,r)
            ad(f,ia,s)=r
          end do
        end do
      end do
      !$omp end parallel do
      call sync_results(ad)
      if(is_root())then
        open(newunit=u,file=trim(prefix)//'_anchors.csv',status='replace')
        call write_header(u)
      end if
      do ia=1,nanchors
        do f=1,4
          if(.not.mask(f))cycle
          do s=1,nstarts
            if(is_root())call write_row(u,ad(f,ia,s),f,anchor_j2(ia),anchor_j3(ia),L,mesh_shift)
            if(better(ad(f,ia,s),anchors(f,ia)))anchors(f,ia)=ad(f,ia,s)
          end do
          if(is_root())write(*,'(A,I0,1X,A,1X,F13.8,1X,I0)')'anchor ',ia,trim(names(f)),anchors(f,ia)%o%e,anchors(f,ia)%status
        end do
      end do
      if(is_root())close(u)
      if(trim(mode)=='point')then
        db(:,1,1)=anchors(:,1)
        ! Endpoint starts and mutual checks are still applied by the neighbor sweep.
      end if
    end if
    unitlog=0
    if(is_root())then
      open(newunit=unitlog,file=trim(prefix)//'_sweeps.csv',status='replace')
      write(unitlog,'(A)')'stage,pass,max_improvement,incomplete_cells'
    end if
    do p=1,row_sweeps
      old=db
      !$omp parallel do collapse(2) schedule(dynamic,1) &
      !$omp private(f,j,prev,idir,ii,i,best,x,r,ia,dist,order,nn,k,s,rng,jj)
      do j=1,ny
        do f=1,4
          if(.not.mask(f))cycle
          if(.not.owns_task(f-1+4*(j-1)))cycle
          prev=result_t();idir=1;if(mod(p,2)==0)idir=-1
          do ii=1,nx
            i=ii;if(idir==-1)i=nx+1-ii
            best=old(f,i,j)
            if(best%status>=0)then
              x=best%x;call polish(g,f,js2(i),js3(j),x,opt,r,.false.)
              if(better(r,best))best=r
            end if
            if(prev%status>=0)then
              x=prev%x;call polish(g,f,js2(i),js3(j),x,opt,r,.false.)
              if(better(r,best))best=r
            end if
            do k=1,2
              jj=j-1;if(k==2)jj=j+1
              if(jj<1.or.jj>ny)cycle
              if(old(f,i,jj)%status<0)cycle
              x=old(f,i,jj)%x;call polish(g,f,js2(i),js3(j),x,opt,r,.false.)
              if(better(r,best))best=r
            end do
            if(.not.have_checkpoint)then
              dist=big
              do ia=1,nanchors;dist(ia)=(js2(i)-anchor_j2(ia))**2+(js3(j)-anchor_j3(ia))**2;end do
              do k=1,min(n_anchor_seeds,nanchors)
                ia=minloc(dist,dim=1);dist(ia)=big
                if(anchors(f,ia)%status<0)cycle
                x=anchors(f,ia)%x;call polish(g,f,js2(i),js3(j),x,opt,r,.false.)
                if(better(r,best))best=r
              end do
            end if
            do s=1,grid_restarts
              call init_rng(rng,seed+10000019_int64*p+1000003_int64*f+10007_int64*j+101_int64*i+s)
              call seed_x(f,js2(i),js3(j),s,rng,x,opt)
              ! Nudge the degenerate diagonal q=0 vacuum away if necessary.
              if(f==4.and.x(6)<1.e-5_dp)x(6)=0.5_dp
              call polish(g,f,js2(i),js3(j),x,opt,r,.false.)
              if(better(r,best))best=r
            end do
            call endpoint_starts(g,f,js2(i),js3(j),old(:,i,j),opt,best)
            if(reanneal_period>0)then
              if(mod(i-1+(j-1)*nx,reanneal_period)==mod(p-1,reanneal_period))then
                call init_rng(rng,seed+50000017_int64*p+2000003_int64*f+10007_int64*j+101_int64*i)
                call seed_x(f,js2(i),js3(j),2+p,rng,x,opt)
                call anneal(g,f,js2(i),js3(j),x,shortopt,rng,r)
                if(better(r,best))best=r
              end if
            end if
            db(f,i,j)=best;prev=best
          end do
        end do
      end do
      !$omp end parallel do
      call sync_results(db,rows=.true.)
      if(is_root())then
        call sweep_report('row',p,old,db,mask,unitlog)
        call save_state(trim(prefix)//'_states.dat',db,js2,js3,L,mesh_shift,opt)
      end if
    end do
    do p=1,neighbor_sweeps
      old=db
      !$omp parallel do collapse(3) schedule(dynamic,1) private(f,i,j,best,x,r,k,ii,jj)
      do j=1,ny
        do i=1,nx
          do f=1,4
            if(.not.mask(f))cycle
            if(.not.owns_task(f-1+4*(i-1+nx*(j-1))))cycle
            best=old(f,i,j)
            do k=1,4
              ii=i;jj=j
              select case(k)
              case(1);ii=i-1
              case(2);ii=i+1
              case(3);jj=j-1
              case(4);jj=j+1
              end select
              if(ii<1.or.ii>nx.or.jj<1.or.jj>ny)cycle
              if(old(f,ii,jj)%status<0)cycle
              x=old(f,ii,jj)%x
              call polish(g,f,js2(i),js3(j),x,opt,r,.false.)
              if(better(r,best))best=r
            end do
            call endpoint_starts(g,f,js2(i),js3(j),old(:,i,j),opt,best)
            db(f,i,j)=best
          end do
        end do
      end do
      !$omp end parallel do
      call sync_results(db)
      if(is_root())then
        call sweep_report('neighbor',p,old,db,mask,unitlog)
        call save_state(trim(prefix)//'_states.dat',db,js2,js3,L,mesh_shift,opt)
      end if
    end do
    if(is_root())then
      close(unitlog)
      call save_csv(trim(prefix),db,js2,js3,L,mesh_shift,mask)
      call save_state(trim(prefix)//'_states.dat',db,js2,js3,L,mesh_shift,opt)
      write(*,'(A,A)')'Wrote ',trim(prefix)//'_{branches,best}.csv and _states.dat'
    end if
    call parallel_finish()
  end subroutine
  subroutine endpoint_starts(g,f,j2,j3,here,opt,best)
    type(mesh_t),intent(in)::g
    integer,intent(in)::f
    real(dp),intent(in)::j2,j3
    type(result_t),intent(in)::here(4)
    type(settings_t),intent(in)::opt
    type(result_t),intent(inout)::best
    real(dp)::x(nv)
    type(result_t)::r
    if(f<3)return
    if(here(1)%status>=0)then
      x=here(1)%x;x(6)=1
      call polish(g,f,j2,j3,x,opt,r,.false.)
      if(better(r,best))best=r
    end if
    if(f==3.and.here(2)%status>=0)then
      x=here(2)%x;x(6)=0
      ! The axial endpoint is the C4-rotated stripe, tested in test_kernel.
      call polish(g,f,j2,j3,x,opt,r,.false.)
      if(better(r,best))best=r
    end if
  end subroutine
  subroutine sweep_report(stage,p,old,db,mask,u)
    character(len=*),intent(in)::stage
    integer,intent(in)::p,u
    type(result_t),intent(in)::old(:,:,:),db(:,:,:)
    logical,intent(in)::mask(4)
    integer::i,j,f,missing
    real(dp)::improvement
    improvement=0;missing=0
    do j=1,size(db,3)
      do i=1,size(db,2)
        if(any(db(:,i,j)%status/=0.and.mask))missing=missing+1
        do f=1,4
          if(.not.mask(f))cycle
          if(old(f,i,j)%o%e>big/2.or.db(f,i,j)%o%e>big/2)cycle
          improvement=max(improvement,old(f,i,j)%o%e-db(f,i,j)%o%e)
        end do
      end do
    end do
    write(*,'(A,1X,I0,A,ES12.4,A,I0)')stage,p,' max improvement=',improvement,' incomplete cells=',missing
    write(u,'(*(g0,:,","))')trim(stage),p,improvement,missing
    flush(u)
  end subroutine
end module
