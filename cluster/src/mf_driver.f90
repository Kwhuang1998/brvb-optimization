module mf_driver
 use mf_base
 use mf_c9_model
 use mf_optimize
 use omp_lib
 implicit none
 private
 public :: run_driver
contains
 subroutine run_driver(default_family)
  character(len=*),intent(in) :: default_family
  integer :: L,nrandom,maxiter,seed,threads,n2,n3,i,j,k,fam,un_best,un_starts,un_bonds,io,ip
  integer :: families(7),nfam,nbest,flag
  real(dp) :: J2,J3,j2min,j2max,j2step,j3min,j3max,j3step,radius,gtol,wall0,wall1
  real(dp),allocatable :: p2(:),p3(:)
  logical :: grid,zero_shells_on_axes,export_kernels
  character(len=256) :: output_prefix,input_file,arg,extra_seed_file
  character(len=16) :: family
  namelist /run/ L,J2,J3,grid,j2min,j2max,j2step,j3min,j3max,j3step,nrandom,maxiter,seed,threads, &
       radius,gtol,zero_shells_on_axes,export_kernels,output_prefix,family,extra_seed_file
  L=48;J2=.3_dp;J3=.5_dp;grid=.false.;j2min=0;j2max=.8_dp;j2step=.1_dp
  j3min=0;j3max=.8_dp;j3step=.1_dp;nrandom=4;maxiter=220;seed=20261020;threads=1
  extra_seed_file='';radius=4;gtol=3e-6_dp;zero_shells_on_axes=.true.;export_kernels=.false.
  output_prefix='results';family=default_family
  if(command_argument_count()>0)then
   call get_command_argument(1,input_file)
   open(newunit=io,file=trim(input_file),status='old',action='read',iostat=flag)
   if(flag/=0)error stop 'Cannot open input namelist'
   read(io,nml=run,iostat=flag);close(io)
   if(flag/=0)error stop 'Invalid &run namelist'
  end if
  if(L<4.or.mod(L,2)/=0)error stop 'L must be even and >=4'
  if(nrandom<0.or.nrandom>70.or.maxiter<1.or.threads<1)error stop 'invalid optimizer settings'
  ! The local numerical stack failed the shared-memory optimizer stress test.
  ! Parallelize independent coupling-point processes with distinct output prefixes.
  if(threads/=1)error stop 'Use threads=1 and separate processes for independent grid cuts'
  call omp_set_num_threads(threads)
  nfam=0
  if(trim(family)=='all')then
   nfam=7;families=[1,2,3,4,5,6,7]
  else if(trim(family)=='legacy')then
   nfam=4;families(1:4)=[1,2,3,4]
  else
   do i=1,7
    if(trim(family)==trim(family_name(i)))then;nfam=1;families(1)=i;end if
   end do
   if(nfam==0)error stop 'family must be all/neel/stripe/axial/diagonal/columnar/plaquette/mixed'
  end if
  if(grid)then
   if(j2step<=0.or.j3step<=0.or.j2max<j2min.or.j3max<j3min)error stop 'invalid grid'
   n2=nint((j2max-j2min)/j2step)+1;n3=nint((j3max-j3min)/j3step)+1
  else;n2=1;n3=1;end if
  allocate(p2(n2*n3),p3(n2*n3));k=0
  do j=1,n3;do i=1,n2
   k=k+1;p2(k)=J2;p3(k)=J3
   if(grid)then;p2(k)=j2min+(i-1)*j2step;p3(k)=j3min+(j-1)*j3step;end if
   if(abs(p2(k))<1e-12_dp)p2(k)=0
   if(abs(p3(k))<1e-12_dp)p3(k)=0
  end do;end do
  open(newunit=un_best,file=trim(output_prefix)//'_best.csv',status='replace',action='write')
  open(newunit=un_starts,file=trim(output_prefix)//'_starts.csv',status='replace',action='write')
  open(newunit=un_bonds,file=trim(output_prefix)//'_bonds.csv',status='replace',action='write')
  write(un_best,'(A)') 'point,L,J2,J3,family,eC9,lambda,gap,nerr,Dx,Dy,pg,status,iterations,evaluations,'// &
     'starts,converged_starts,x1,x2,x3,x4,x5,x6,eta,active_radius,wall_seconds,'// &
     'projection_pmin,projection_pmax,su2_error,ewick_at_parent'
  write(un_starts,'(A)') 'point,L,J2,J3,family,start,eC9,pg,status,nerr,iterations,evaluations,'// &
     'x01,x02,x03,x04,x05,x06,x1,x2,x3,x4,x5,x6'
  write(un_bonds,'(A)') 'point,L,J2,J3,family,s,x,y,Bx,By,Bdiag_plus,Bdiag_minus,B2x,B2y,n_s'
  write(*,'(A,I0,A,I0,A,I0)') 'L=',L,' points=',n2*n3,' OpenMP threads=',threads
  write(*,'(A)') 'Objective: C9 CENTRAL bonds, four VBC anchors, density-one Gaussian parent; neel includes gapped zero flux.'
  wall0=omp_get_wtime()
  !$omp parallel do schedule(dynamic) default(shared) private(ip)
  do ip=1,n2*n3
   call run_point(ip,p2(ip),p3(ip))
  end do
  !$omp end parallel do
  wall1=omp_get_wtime();close(un_best);close(un_starts);close(un_bonds)
  write(*,'(A,F12.3)') 'Completed. elapsed wall seconds=',wall1-wall0
 contains
  subroutine run_point(idx,a,b)
   integer,intent(in) :: idx
   real(dp),intent(in) :: a,b
   type(mf_context) c
   type(opt_result) best(7),trial
   real(dp) seeds(6,100),lo(6),hi(6),t0,elapsed,g(6),old_energy,lowest
   type(mf_result) rr
   integer nseed,nconv,ifam,f,s,ev0,i,j,chosen,active,ntry
   integer(int64) rng
   character(len=256) filename
   call init_context(c,L,a,b);best=opt_result()
   rng=modulo(int(seed,int64)+int(nint(a*1e4_dp),int64)*101+int(nint(b*1e4_dp),int64)*29,2147483646_int64)+1
   ! A standalone VBS executable still computes a uniform seed in the same convention.
   if(nfam==1.and.families(1)>=3)then
    call parameter_bounds(1,a,b,radius,zero_shells_on_axes,lo,hi)
    seeds=0;seeds(1:2,1)=[.7_dp*a,.6_dp*b]
    call bfgs_minimize(c,1,seeds(:,1),lo,hi,maxiter,gtol,best(1))
   end if
   do ifam=1,nfam
    f=families(ifam);t0=omp_get_wtime();ev0=c%calls;nconv=0
    call parameter_bounds(f,a,b,radius,zero_shells_on_axes,lo,hi)
    call make_seeds(c,f,nrandom,rng,best,seeds,nseed)
    if(len_trim(extra_seed_file)>0)call append_external_seeds(extra_seed_file,a,b,f,seeds,nseed)
    do s=1,nseed
     call bfgs_minimize(c,f,seeds(:,s),lo,hi,maxiter,gtol,trial)
     if(trial%status==0)nconv=nconv+1
     if(trial%mf%info==0)then
      if(trial%mf%energy<best(f)%mf%energy-1e-11_dp.or. &
         (abs(trial%mf%energy-best(f)%mf%energy)<1e-11_dp.and.trial%pg<best(f)%pg)) best(f)=trial
     end if
     !$omp critical(output)
     write(un_starts,'(I0,",",I0,2(",",ES25.16),",",A,",",I0,2(",",ES25.16),",",I0,",",ES25.16,2(",",I0),12(",",ES25.16))') &
       idx,L,a,b,trim(family_name(f)),s,trial%mf%energy,trial%pg,trial%status,trial%mf%nerr, &
       trial%iterations,trial%evaluations,seeds(:,s),trial%x
     flush(un_starts)
     !$omp end critical(output)
    end do
    ! Snap only symmetry-equivalent tiny distortions, and only after re-evaluation.
    if(f>=5.and.best(f)%mf%info==0)then
     block
      real(dp) xz(6),dz(5)
      xz=best(f)%x
      do i=1,ndim(f)
       if(abs(xz(i))<2e-7_dp)xz(i)=0
      end do
      call evaluate(c,f,xz,rr,g)
      if(rr%info==0.and.rr%energy<=best(f)%mf%energy+5e-10_dp)then
       best(f)%x=xz;best(f)%mf=rr;best(f)%g=g
       best(f)%pg=maxval(abs(projected_gradient(xz,g,lo,hi)))
       if(best(f)%pg<gtol)best(f)%status=0
      end if
     end block
    end if
    elapsed=omp_get_wtime()-t0;active=0
    do i=1,ndim(f)
     if(hi(i)==radius.and.abs(best(f)%x(i))>=radius-1e-5_dp)active=1
    end do
    !$omp critical(output)
    write(un_best,'(I0,",",I0,2(",",ES25.16),",",A,7(",",ES25.16),5(",",I0),7(",",ES25.16),",",I0,5(",",ES25.16))') &
     idx,L,a,b,trim(family_name(f)),best(f)%mf%energy,best(f)%mf%lambda,best(f)%mf%gap, &
     best(f)%mf%nerr,best(f)%mf%Dx,best(f)%mf%Dy,best(f)%pg,best(f)%status,best(f)%iterations, &
     c%calls-ev0,nseed,nconv,best(f)%x,best(f)%mf%eta,active,elapsed, &
     best(f)%mf%pmin,best(f)%mf%pmax,best(f)%mf%su2_error,best(f)%mf%ewick
    do i=1,4
     write(un_bonds,'(I0,",",I0,2(",",ES25.16),",",A,3(",",I0),7(",",ES25.16))') &
       idx,L,a,b,trim(family_name(f)),i,c%rho(:,i),best(f)%mf%bond(i,:),best(f)%mf%number(i)
    end do
    flush(un_best);flush(un_bonds)
    !$omp end critical(output)

   end do
   lowest=huge(1._dp);chosen=1
   do i=1,nfam
    f=families(i)
    if(best(f)%mf%energy<lowest-1e-8_dp)then;lowest=best(f)%mf%energy;chosen=f;end if
   end do
   !$omp critical(output)
   write(*,'(A,I0,A,2F8.3,1X,A,1X,ES25.16,A)')'point ',idx,' (J2,J3)=',a,b,trim(family_name(chosen)),lowest,' completed'
   flush(6)
   !$omp end critical(output)
  end subroutine
 end subroutine

 subroutine append_external_seeds(filename,j2,j3,fam,seeds,nseed)
  character(len=*),intent(in) :: filename
  real(dp),intent(in) :: j2,j3
  integer,intent(in) :: fam
  real(dp),intent(inout) :: seeds(6,100)
  integer,intent(inout) :: nseed
  character(len=1024) line
  integer un,ios,ff
  real(dp) a,b,x(6)
  open(newunit=un,file=filename,status='old',action='read',iostat=ios)
  if(ios/=0)error stop 'Cannot open extra_seed_file'
  do
   read(un,'(A)',iostat=ios)line
   if(ios/=0)exit
   if(len_trim(line)==0)cycle
   if(line(1:1)=='#')cycle
   read(line,*,iostat=ios)a,b,ff,x
   if(ios/=0)error stop 'Malformed extra_seed_file row (J2 J3 family_id x1...x6)'
   if(ff/=fam.or.abs(a-j2)>1e-7_dp.or.abs(b-j3)>1e-7_dp)cycle
   if(nseed>=100)error stop 'Too many external seeds; maximum combined total is 100'
   nseed=nseed+1;seeds(:,nseed)=x
  end do
  close(un)
 end subroutine
end module
