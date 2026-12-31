! MPI backend: all MPI calls run on the main thread, outside OpenMP regions.
! Explicit numeric packing avoids compiler-dependent derived-type padding.
module square_parallel
  use mpi_f08
  use square_base, only: dp, result_t
  implicit none
  private
  public :: parallel_init, parallel_finish, is_root, owns_task, sync_results, world_rank, world_size
  integer :: world_rank=0, world_size=1
  integer,parameter :: nr=38, ni=5
  logical :: started_here=.false.
contains
  subroutine check_mpi(ierr)
    integer,intent(in)::ierr
    integer::abort_error
    if(ierr/=MPI_SUCCESS)call MPI_Abort(MPI_COMM_WORLD,ierr,abort_error)
  end subroutine
  subroutine parallel_init()
    integer::provided,ierr
    logical::initialized
    call MPI_Initialized(initialized,ierr)
    call check_mpi(ierr)
    if(.not.initialized)then
      call MPI_Init_thread(MPI_THREAD_FUNNELED,provided,ierr)
      started_here=.true.
    else
      call MPI_Query_thread(provided,ierr)
    end if
    call check_mpi(ierr)
    if(provided<MPI_THREAD_FUNNELED)then
      call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    end if
    call MPI_Comm_rank(MPI_COMM_WORLD,world_rank,ierr)
    call check_mpi(ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,world_size,ierr)
    call check_mpi(ierr)
  end subroutine
  subroutine parallel_finish()
    integer::ierr
    if(started_here)then
      call MPI_Finalize(ierr)
      started_here=.false.
    end if
  end subroutine
  logical function is_root()
    is_root=world_rank==0
  end function
  logical function owns_task(index)
    integer,intent(in)::index ! zero based, independent of thread scheduling
    owns_task=modulo(index,world_size)==world_rank
  end function
  subroutine pack_result(r,v,w)
    type(result_t),intent(in)::r
    real(dp),intent(out)::v(nr)
    integer,intent(out)::w(ni)
    v=[r%x,r%pg,r%o%e,r%o%number,r%o%objective,r%o%penalty, &
       r%o%abar,r%o%bbar,r%o%lambda,r%o%edge,r%o%eta,r%o%gap, &
       r%o%gap_scaled,r%o%nsoft,r%o%kx,r%o%ky,r%o%scale, &
       r%penalty_stage_e,r%penalty_stage_n,r%penalty_stage_f,r%penalty_stage_pg,r%rho_final]
    w=[r%o%soft_count,r%status,r%neval,r%iterations,r%wall]
  end subroutine
  subroutine unpack_result(v,w,r)
    real(dp),intent(in)::v(nr)
    integer,intent(in)::w(ni)
    type(result_t),intent(out)::r
    r%x=v(1:7);r%pg=v(8)
    r%o%e=v(9);r%o%number=v(10);r%o%objective=v(11);r%o%penalty=v(12)
    r%o%abar=v(13:18);r%o%bbar=v(19:24)
    r%o%lambda=v(25);r%o%edge=v(26);r%o%eta=v(27);r%o%gap=v(28)
    r%o%gap_scaled=v(29);r%o%nsoft=v(30);r%o%kx=v(31);r%o%ky=v(32);r%o%scale=v(33)
    r%penalty_stage_e=v(34);r%penalty_stage_n=v(35);r%penalty_stage_f=v(36)
    r%penalty_stage_pg=v(37);r%rho_final=v(38)
    r%o%soft_count=w(1);r%status=w(2);r%neval=w(3);r%iterations=w(4);r%wall=w(5)
  end subroutine
  subroutine sync_results(db,rows)
    type(result_t),intent(inout)::db(:,:,:)
    logical,optional,intent(in)::rows
    integer::a,b,c,owner,task,nlocal,pos,ierr,r,total
    integer::counts(0:world_size-1),offsets(0:world_size-1),cursor(0:world_size-1)
    real(dp),allocatable::sendr(:,:),recvr(:,:)
    integer,allocatable::sendi(:,:),recvi(:,:)
    logical::by_row
    if(world_size==1)return
    by_row=.false.;if(present(rows))by_row=rows
    counts=0;total=size(db)
    do c=1,size(db,3)
      do b=1,size(db,2)
        do a=1,size(db,1)
          task=a-1+size(db,1)*(b-1+size(db,2)*(c-1))
          if(by_row)task=a-1+size(db,1)*(c-1)
          owner=modulo(task,world_size)
          counts(owner)=counts(owner)+1
        end do
      end do
    end do
    offsets(0)=0
    do r=1,world_size-1
      offsets(r)=offsets(r-1)+counts(r-1)
    end do
    nlocal=counts(world_rank)
    allocate(sendr(nr,max(1,nlocal)),sendi(ni,max(1,nlocal)),recvr(nr,total),recvi(ni,total))
    pos=0
    do c=1,size(db,3)
      do b=1,size(db,2)
        do a=1,size(db,1)
          task=a-1+size(db,1)*(b-1+size(db,2)*(c-1))
          if(by_row)task=a-1+size(db,1)*(c-1)
          if(.not.owns_task(task))cycle
          pos=pos+1
          call pack_result(db(a,b,c),sendr(:,pos),sendi(:,pos))
        end do
      end do
    end do
    call MPI_Allgatherv(sendr,nr*nlocal,MPI_DOUBLE_PRECISION,recvr,nr*counts,nr*offsets, &
                       MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,ierr)
    call check_mpi(ierr)
    call MPI_Allgatherv(sendi,ni*nlocal,MPI_INTEGER,recvi,ni*counts,ni*offsets,MPI_INTEGER,MPI_COMM_WORLD,ierr)
    call check_mpi(ierr)
    cursor=offsets
    do c=1,size(db,3)
      do b=1,size(db,2)
        do a=1,size(db,1)
          task=a-1+size(db,1)*(b-1+size(db,2)*(c-1))
          if(by_row)task=a-1+size(db,1)*(c-1)
          owner=modulo(task,world_size);cursor(owner)=cursor(owner)+1;pos=cursor(owner)
          call unpack_result(recvr(:,pos),recvi(:,pos),db(a,b,c))
        end do
      end do
    end do
  end subroutine
end module
