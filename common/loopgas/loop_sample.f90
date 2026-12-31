module loop_sampler
  use rvb_statistics
  use loop_coverings
  implicit none
  private
  public :: sample_loops
contains
  logical function sample_loops(g,z,x,parent,j2,j3,ip,batch,seed,draws,burn,review,path,ev) result(ok)
    type(lattice),intent(in) :: g
    type(state),intent(in) :: z
    logical,intent(in) :: parent,review
    integer,intent(in) :: ip,batch,draws,burn
    integer(i8),intent(in) :: seed
    real(dp),intent(in) :: x(:),j2,j3
    character(*),intent(in) :: path
    type(estimate),intent(out) :: ev
    type(covering) :: c
    real(dp) :: u(6+2*(g%shells-1))
    integer :: local,top,chunk,start,s,t,hit,first,k,ns
    integer,parameter :: nohit=huge(1)
    call c%start(g,z%a,seed+rank_id)
    u=0; ok=.false.; ns=g%shells-1
    local=draws/ranks+merge(1,0,rank_id<mod(draws,ranks))
    top=burn+(draws+ranks-1)/ranks
    chunk=merge(64,top,c%signed_bonds)
    do start=1,top,chunk
      hit=nohit
      sweeps: do s=start,min(start+chunk-1,burn+local)
        do t=1,2
          if(c%worm(g)) then
            hit=((s-start)*2+t-1)*ranks+rank_id
            exit sweeps
          end if
        end do
        call c%recolor(g)
        if(s>burn) call c%observe(g,j2,j3,u,review)
      end do sweeps
      if(c%signed_bonds) then
        call MPI_Allreduce(hit,first,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD)
        if(first/=nohit) then
          if(first==hit) then
            call require(c%valid(g),'Invalid negative covering')
            call save_stop()
          end if
          call MPI_Barrier(MPI_COMM_WORLD)
          return
        end if
      end if
    end do
    call require(c%valid(g),'Invalid matching')
    do k=2,g%shells
      if(z%a(k)==0) cycle
      u(5+k)=u(5+k)/z%a(k)
      u(5+ns+k)=u(5+ns+k)/z%a(k)
    end do
    call summarize(u,z,parent,.true.,draws,ev)
    ok=.true.
  contains
    subroutine save_stop()
      integer :: f,i,j,layer,neg
      neg=sum(c%counts,mask=z%a<0)
      call require(mod(neg,2)==1,'Expected an odd number of negative bonds')
      open(newunit=f,file=path//'/STOP_amplitudes.csv',status='new')
      write(f,'(a)') 'dx,dy,a_over_a10,count_bra_ket,negative_bonds'
      do i=1,g%shells
        write(f,'(*(g0,:,","))') g%dx(i),g%dy(i),z%a(i),c%counts(i),merge(c%counts(i),0,z%a(i)<0)
      end do
      close(f)
      open(newunit=f,file=path//'/STOP_cover.csv',status='new')
      write(f,'(a)') 'layer,site_A_0based,site_B_0based,dx,dy,a_over_a10'
      do layer=1,2
        do i=1,g%half
          j=c%ab(i,layer); k=g%shell(i,j)
          write(f,'(*(g0,:,","))') layer-1,g%a(i)-1,g%b(j)-1,g%dx(k),g%dy(k),z%a(k)
        end do
      end do
      close(f)
      open(newunit=f,file=path//'/STOP_negative.txt',status='new')
      write(f,'(a)') 'reason=negative_loop_weight','sign=-1'
      write(f,'(a,i0)') 'index=',ip,'batch=',batch,'rank=',rank_id,'seed=',seed+rank_id
      write(f,'(a,g0)') 'J2=',j2,'J3=',j3
      write(f,'(a)') 'kind='//trim(merge('independent','train      ',review)), &
                     'phase='//trim(merge('burn    ','sampling',s<=burn))
      write(f,'(a,i0)') 'sweep_in_phase=',merge(s,s-burn,s<=burn),'worm=',t,'negative_bonds=',neg
      if(parent) write(f,'(a,g0)') 'w2=',x(1),'w3=',x(2),'h=',x(3),'gap_L_lambda=',z%gap
      close(f)
    end subroutine
  end function
end module
