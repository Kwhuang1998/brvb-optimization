module rvb_timing
  use mpi
  use bvmc_precision, only: dp
  implicit none
  private
  public :: timing_configure,timing_set_epoch,timing_reset,timing_start,timing_end,timing_flush
  public :: pt_total,pt_pilot,pt_pilot_mpi,pt_warmup,pt_moves,pt_gradient,pt_eloc
  public :: pt_observables,pt_misc,pt_progress,pt_wait,pt_statistics,pt_perm
  integer,parameter :: pt_total=1,pt_pilot=2,pt_pilot_mpi=3,pt_warmup=4,pt_moves=5
  integer,parameter :: pt_gradient=6,pt_eloc=7,pt_observables=8,pt_misc=9
  integer,parameter :: pt_progress=10,pt_wait=11,pt_statistics=12,pt_perm=13,nstage=13
  character(24),parameter :: names(nstage)=[character(24)::'total','pilot_compute','pilot_collectives', &
    'warmup','mc_proposals','analytic_gradient','batch_eloc','observables_total', &
    'sample_bookkeeping','mpi_progress','end_sampling_wait','statistics','scalar_permanent']
  logical :: enabled=.false.
  integer :: current_epoch=0,current_point=0,call_id=0
  real(dp) :: current_j2=0,current_j3=0
  real(dp) :: measured(3,nstage)=0
  character(1024) :: destination=''
  character(64) :: job='local',hostname=''
  character(64),allocatable :: hosts(:)
contains
  subroutine timing_configure()
    integer :: rank,nproc,ierr,iu,ios,nchar,i
    character(160) :: affinity,line
    character(160),allocatable :: all_affinity(:)
    call get_environment_variable('RVB_TIMING_DIR',destination,status=ios)
    enabled=ios==0.and.len_trim(destination)>0
    if(.not.enabled)return
    call get_environment_variable('LSB_JOBID',job,status=ios)
    if(ios/=0.or.len_trim(job)==0)job='local'
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD,nproc,ierr)
    block
      character(MPI_MAX_PROCESSOR_NAME) :: fullhost
      call MPI_GET_PROCESSOR_NAME(fullhost,nchar,ierr)
      hostname=fullhost
    end block
    affinity='unknown'
    open(newunit=iu,file='/proc/self/status',status='old',iostat=ios)
    if(ios==0)then
      do
        read(iu,'(a)',iostat=ios)line
        if(ios/=0)exit
        if(index(line,'Cpus_allowed_list:')==1)affinity=adjustl(line(19:))
      end do
      close(iu)
    end if
    allocate(hosts(nproc),all_affinity(nproc))
    call MPI_GATHER(hostname,64,MPI_CHARACTER,hosts,64,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_GATHER(affinity,160,MPI_CHARACTER,all_affinity,160,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    if(rank==0)then
      open(newunit=iu,file=trim(destination)//'/rank_map-'//trim(job)//'.csv',status='replace')
      write(iu,'(a)')'rank,host,allowed_cpus'
      do i=1,nproc
        write(iu,'(i0,4a)')i-1,',',trim(hosts(i)),',"',trim(all_affinity(i))//'"'
      end do
      close(iu)
    end if
  end subroutine

  subroutine timing_set_epoch(epoch,point,j2,j3)
    integer,intent(in)::epoch
    integer,optional,intent(in)::point
    real(dp),optional,intent(in)::j2,j3
    current_epoch=epoch
    if(present(point))current_point=point
    if(present(j2))current_j2=j2
    if(present(j3))current_j3=j3
  end subroutine

  subroutine timing_reset()
    measured=0
    if(enabled)call_id=call_id+1
  end subroutine

  subroutine timing_start(stamp)
    real(dp),intent(out)::stamp(2)
    stamp=0
    if(.not.enabled)return
    call cpu_time(stamp(1))
    stamp(2)=MPI_WTIME()
  end subroutine

  subroutine timing_end(stage,stamp)
    integer,intent(in)::stage
    real(dp),intent(in)::stamp(2)
    real(dp)::now_cpu,now_wall
    if(.not.enabled)return
    now_wall=MPI_WTIME()
    call cpu_time(now_cpu)
    measured(1,stage)=measured(1,stage)+now_cpu-stamp(1)
    measured(2,stage)=measured(2,stage)+now_wall-stamp(2)
    measured(3,stage)=measured(3,stage)+1
  end subroutine

  subroutine timing_flush(comm,samples,gradient)
    integer,intent(in)::comm,samples
    logical,intent(in)::gradient
    integer :: rank,nproc,ierr,iu,i,s,slow
    logical :: exists
    real(dp),allocatable :: all_times(:,:,:)
    if(.not.enabled)return
    call MPI_COMM_RANK(comm,rank,ierr);call MPI_COMM_SIZE(comm,nproc,ierr)
    allocate(all_times(3,nstage,nproc))
    call MPI_GATHER(measured,3*nstage,MPI_DOUBLE_PRECISION,all_times,3*nstage,MPI_DOUBLE_PRECISION,0,comm,ierr)
    if(rank/=0)return
    inquire(file=trim(destination)//'/timing-'//trim(job)//'.csv',exist=exists)
    open(newunit=iu,file=trim(destination)//'/timing-'//trim(job)//'.csv',position='append')
    if(.not.exists)then
      write(iu,'(a)',advance='no')'point,J2,J3,epoch,call,rank,host,samples_per_chain,gradient'
      do s=1,nstage
        write(iu,'(6a)',advance='no')',',trim(names(s))//'_cpu_s',',',trim(names(s))//'_wall_s',',',trim(names(s))//'_calls'
      end do
      write(iu,*)
    end if
    do i=1,nproc
      write(iu,'(i0,2(",",f12.8),",")',advance='no')current_point,current_j2,current_j3
      write(iu,'(3(i0,","),a,",",i0,",",l1)',advance='no')current_epoch,call_id,i-1,trim(hosts(i)),samples,gradient
      do s=1,nstage
        write(iu,'(2(",",es18.10),",",i0)',advance='no')all_times(1:2,s,i),nint(all_times(3,s,i))
      end do
      write(iu,*)
    end do
    close(iu)
    do s=1,nstage
      slow=maxloc(all_times(2,s,:),dim=1)
      write(*,'(a,i0,2a,3(a,es11.3),a,i0,2a)')'CPU_PROFILE epoch=',current_epoch,' stage=',trim(names(s)), &
        ' mean_cpu_s=',sum(all_times(1,s,:))/nproc,' mean_wall_s=',sum(all_times(2,s,:))/nproc, &
        ' max_wall_s=',all_times(2,s,slow),' rank=',slow-1,' host=',trim(hosts(slow))
    end do
    flush(6)
  end subroutine
end module rvb_timing
