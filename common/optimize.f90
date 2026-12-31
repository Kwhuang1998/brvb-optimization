module rvb_scan
  use scan_io
  use loop_sampler
  use spin_sampler
  use complementary_permanents, only: spin_kernel
  use rvb_lbfgs
  implicit none
  private
  public :: run
contains
  subroutine run(side,parent,loop)
    integer,intent(in) :: side
    logical,intent(in) :: parent,loop
    type(lattice) :: g
    type(scan_config) :: cfg
    type(spin_kernel) :: kernel
    type(optimizer) :: engine
    type(state) :: z
    type(estimate) :: e,prev
    logical :: review,pass,done,near,ok
    real(dp),allocatable :: x(:)
    real(dp) :: j2,j3
    integer :: ip,batch,updates,trace,summary,rc,ios
    integer(i8) :: seed
    character(32) :: status
    character(4096) :: input,path
    call MPI_Init()
    call MPI_Comm_rank(MPI_COMM_WORLD,rank_id)
    call MPI_Comm_size(MPI_COMM_WORLD,ranks)
    call require(command_argument_count()==2.and.ranks>=2.and.ranks<=4096, &
      'Expected mpirun -n 2 PROGRAM INPUT NEW_OUTPUT_DIRECTORY')
    call get_command_argument(1,input,status=ios)
    call require(ios==0.and.len_trim(input)>0,'Invalid input path')
    call get_command_argument(2,path,status=ios)
    call require(ios==0.and.len_trim(path)>0,'Invalid output path')
    call g%init(side)
    if(.not.loop) call kernel%init(g)
    call read_config(trim(input),g,parent,cfg)
    if(rank_id==0) call new_outputs(trim(path),g,parent,loop,trace,summary)
    call MPI_Barrier(MPI_COMM_WORLD)
    x=cfg%x; rc=0
    points: do ip=1,cfg%points
      j2=cfg%j(1,ip); j3=cfg%j(2,ip)
      call engine%start(g,x,parent)
      review=.false.; updates=0
      do batch=1,cfg%batches+1
        call require(build_state(g,x,parent,z),'Invalid state during optimization')
        ! Consecutive rank seeds occupy disjoint blocks for every batch.
        seed=cfg%seed+(int(ip-1,i8)*(cfg%batches+1)+batch-1)*ranks
        if(loop) then
          ok=sample_loops(g,z,x,parent,j2,j3,ip,batch,seed,cfg%draws,cfg%burn,review,trim(path),e)
          if(.not.ok) then
            if(rank_id==0) print '(a)','Negative covering weight. See STOP_* in '//trim(path)
            rc=3
            exit points
          end if
        else
          call sample_spins(g,kernel,z,parent,j2,j3,seed,cfg%draws,cfg%burn,e)
        end if
        near=e%excess(x,parent)<=cfg%tolerance
        pass=.false.
        if(review) pass=updates>=3.and.near.and.prev%excess(x,parent)<=cfg%tolerance.and. &
           abs(e%energy-prev%energy)<=3.5_dp*hypot(e%error,prev%error)+2.e-5_dp
        done=review.and.(pass.or.batch>=cfg%batches)
        status='pending'
        if(done) status='limit_unconfirmed'
        if(pass) status='MC_pass'
        if(rank_id==0) then
          call save_batch(trace,cfg,ip,batch,review,seed,updates,status,parent,loop,x,z,e)
          print '(a,i0,a,i0,a,f15.10,a,es11.4,1x,a)','point ',ip,' batch ',batch,' E/N=',e%energy,' SE=',e%error,trim(status)
          if(done) call save_batch(summary,cfg,ip,batch,review,seed,updates,status,parent,loop,x,z,e)
        end if
        if(done) exit
        if(.not.review.and.((updates>=3.and.near).or.batch>=cfg%batches)) then
          prev=e; review=.true.; cycle
        end if
        if(review) call engine%reset()
        review=.false.
        call engine%step(g,x,e%grad,updates)
        updates=updates+1
      end do
    end do points
    if(rank_id==0) then
      close(trace); close(summary)
    end if
    call MPI_Finalize()
    if(rc/=0) stop 3
  end subroutine
end module
