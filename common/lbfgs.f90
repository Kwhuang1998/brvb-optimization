module rvb_lbfgs
  use rvb_model
  implicit none
  private
  public :: optimizer
  integer,parameter :: memory=7
  type optimizer
    logical :: parent, fixed=.false., have_old=.false.
    integer :: n=0
    real(dp),allocatable :: old_x(:),old_g(:),scale(:),s(:,:),y(:,:)
    real(dp) :: rho(memory)
  contains
    procedure :: start
    procedure :: reset
    procedure :: step
    procedure :: precondition
  end type
contains
  subroutine start(self,g,x,parent)
    class(optimizer),intent(out) :: self
    type(lattice),intent(in) :: g
    real(dp),intent(in) :: x(:)
    logical,intent(in) :: parent
    integer :: n
    n=size(x); self%parent=parent
    allocate(self%s(n,memory),self%y(n,memory),self%scale(n))
    self%scale=1
    if(.not.parent) self%scale=max(.001_dp,abs(x))*8/g%mult(2:)
  end subroutine

  subroutine reset(self)
    class(optimizer),intent(inout) :: self
    self%n=0; self%have_old=.false.
  end subroutine

  function precondition(self,x) result(v)
    class(optimizer),intent(in) :: self
    real(dp),intent(in) :: x(:)
    real(dp) :: v(size(x))
    if(self%parent) then
      v=[3.396_dp*x(1)-2.258_dp*x(2),-2.258_dp*x(1)+1.772_dp*x(2),2*x(3)]
      if(self%fixed) v(3)=0
    else
      v=x*self%scale
    end if
  end function

  subroutine step(self,geo,x,gradient,iter)
    class(optimizer),intent(inout) :: self
    type(lattice),intent(in) :: geo
    real(dp),intent(inout) :: x(:)
    real(dp),intent(in) :: gradient(:)
    integer,intent(in) :: iter
    type(state) :: test
    real(dp),dimension(size(x)) :: g,s,y,q,d,cap,trial
    real(dp) :: curvature,t(memory),alpha,fac
    logical :: fixed,bound
    integer :: i,n
    bound=self%parent.and.x(3)==0
    fixed=bound.and.gradient(3)>=0
    g=gradient
    if(fixed) g(3)=0
    if(fixed.neqv.self%fixed) call self%reset()
    self%fixed=fixed
    if(self%have_old) then
      s=x-self%old_x; y=g-self%old_g
      curvature=dot_product(s,y)
      if(curvature>max(1.e-14_dp,.005_dp*sqrt(dot_product(s,s)*dot_product(y,y)))) then
        if(self%n==memory) then
          self%s(:,:memory-1)=self%s(:,2:)
          self%y(:,:memory-1)=self%y(:,2:)
          self%rho(:memory-1)=self%rho(2:)
          self%n=memory-1
        end if
        self%n=self%n+1
        self%s(:,self%n)=s; self%y(:,self%n)=y; self%rho(self%n)=1/curvature
      end if
    end if
    self%old_x=x; self%old_g=g; self%have_old=.true.
    n=self%n; q=g
    do i=n,1,-1
      t(i)=self%rho(i)*dot_product(self%s(:,i),q)
      q=q-t(i)*self%y(:,i)
    end do
    d=self%precondition(q)
    if(n>0) then
      y=self%y(:,n)
      fac=dot_product(self%s(:,n),y)/dot_product(y,self%precondition(y))
      d=d*min(5._dp,max(.02_dp,fac))
    end if
    do i=1,n
      d=d+self%s(:,i)*(t(i)-self%rho(i)*dot_product(self%y(:,i),d))
    end do
    if(fixed.or.(bound.and.d(3)>0)) d(3)=0
    if(dot_product(d,g)<=0) d=self%precondition(g)
    if(bound.and.d(3)>0) d(3)=0
    if(self%parent) then
      cap=[.007_dp,.007_dp,.023_dp]
    else
      cap=min(.012_dp,max(.00025_dp,.30_dp*abs(x)))
    end if
    alpha=merge(.72_dp,.42_dp,iter<8)/max(1._dp,maxval(abs(d)/cap))
    if(self%parent.and.d(3)>0) alpha=min(alpha,x(3)/d(3))
    do i=1,32
      trial=x-alpha*d
      if(self%parent.and.trial(3)<1.e-14_dp) trial(3)=0
      if(build_state(geo,trial,self%parent,test)) then
        x=trial
        return
      end if
      alpha=alpha*.5_dp
    end do
    call self%reset()
  end subroutine
end module
