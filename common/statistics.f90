module rvb_statistics
  use mpi_f08
  use rvb_model
  implicit none
  integer :: rank_id, ranks
  type :: estimate
    real(dp) :: energy=0, error=0, ratio=0, ess=0, acceptance=0, diagnostic=0, diagnostic_se=0
    real(dp),allocatable :: grad(:),se(:)
  contains
    procedure :: excess
  end type
contains
  subroutine require(ok,message)
    logical,intent(in) :: ok
    character(*),intent(in) :: message
    integer :: ierr
    if(ok) return
    write(*,'(a,i0,2a)') 'Rank ',rank_id,': ',message
    call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    error stop
  end subroutine

  real(dp) function excess(self,x,parent)
    class(estimate),intent(in) :: self
    real(dp),intent(in) :: x(:)
    logical,intent(in) :: parent
    real(dp) :: v(size(x))
    v=self%grad
    if(parent.and.x(3)==0.and.v(3)>0) v(3)=0
    excess=max(0._dp,maxval(abs(v)-2*self%se))
  end function

  ! Sufficient statistics per rank:
  ! draws, weight, energy numerator, squared weight, accepted, auxiliary observable,
  ! then shell derivatives of the normalization and of the energy numerator.
  subroutine summarize(local,z,parent,loop,draws,ev)
    real(dp),intent(in) :: local(:)
    type(state),intent(in) :: z
    logical,intent(in) :: parent,loop
    integer,intent(in) :: draws
    type(estimate),intent(out) :: ev
    real(dp),allocatable :: chains(:,:),value(:),avg(:),err(:),v(:),delta(:)
    real(dp) :: total(size(local))
    integer :: i,n,nd,ns
    ns=size(z%a)-1; n=size(local); nd=merge(3,ns,parent)
    allocate(chains(n,ranks),value(nd+3),avg(nd+3),err(nd+3),v(nd+3),delta(nd+3))
    call MPI_Allgather(local,n,MPI_DOUBLE_PRECISION,chains,n,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD)
    total=sum(chains,dim=2)
    call require(total(1)==draws.and.total(2)>0.and.total(4)>0,'Invalid weight or sample count')
    call evaluate(total,value)
    avg=0; err=0
    do i=1,ranks
      call evaluate(total-chains(:,i),v)
      delta=v-avg; avg=avg+delta/i; err=err+delta*(v-avg)
    end do
    err=sqrt(max(err,0._dp)*(ranks-1)/ranks)
    call require(all(ieee_is_finite(value)).and.all(ieee_is_finite(err)),'Nonfinite estimate')
    ev%energy=value(1); ev%error=err(1); ev%ratio=value(2)
    ev%ess=total(2)**2/total(4)
    ev%diagnostic=value(3); ev%diagnostic_se=err(3)
    ev%grad=value(4:); ev%se=err(4:)
    if(loop) then
      call require(ev%ess>.95_dp*draws,'Loop weight concentration too high')
    else
      ev%acceptance=total(5)/(6._dp*draws)
      call require(ev%ratio>6*err(2).and.ev%acceptance>0,'Unreliable spin-basis estimator')
    end if
  contains
    subroutine evaluate(t,result)
      real(dp),intent(in) :: t(:)
      real(dp),intent(out) :: result(:)
      real(dp) :: shell_gradient(ns)
      call require(t(2)>0,'Zero jackknife normalization')
      result(1:3)=[t(3)/t(2),t(2)/t(1),t(6)/t(2)]
      shell_gradient=(t(7+ns:)-result(1)*t(7:6+ns))/t(2)
      if(parent) then
        result(4:)=matmul(z%da(:,2:),shell_gradient)
      else
        result(4:)=shell_gradient
      end if
    end subroutine
  end subroutine
end module
