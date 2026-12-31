module rvb_model
  use iso_fortran_env, only: dp => real64, i8 => int64
  use ieee_arithmetic, only: ieee_is_finite
  implicit none

  type :: lattice
    integer :: side, sites, half, shells
    integer, allocatable :: a(:), b(:), sub(:), dx(:), dy(:), mult(:)
    integer, allocatable :: edge(:,:), orbit(:)
  contains
    procedure :: init => init_geometry
    procedure :: site
    procedure :: translate
    procedure :: shell
  end type

  type :: state
    real(dp), allocatable :: a(:), da(:,:)
    real(dp) :: gap=-1, lambda=0, f2=0, f3=0
    integer :: kx=0, ky=0
  end type

contains
  ! Site labels are one-based, Cartesian coordinates start at zero.
  pure integer function site(g,x,y)
    class(lattice),intent(in) :: g
    integer,intent(in) :: x,y
    site=1+modulo(x,g%side)+g%side*modulo(y,g%side)
  end function

  pure integer function translate(g,i,offset)
    class(lattice),intent(in) :: g
    integer,intent(in) :: i,offset
    integer :: x,y
    x=g%a(i)-1; y=g%b(offset)-1
    translate=g%sub(g%site(mod(x,g%side)+mod(y,g%side),x/g%side+y/g%side))
  end function

  pure integer function shell(g,i,j)
    class(lattice),intent(in) :: g
    integer,intent(in) :: i,j
    integer :: x,y
    x=g%a(i)-1; y=g%b(j)-1
    shell=g%orbit(g%sub(g%site(mod(y,g%side)-mod(x,g%side),y/g%side-x/g%side)))
  end function

  subroutine init_geometry(g,side)
    class(lattice),intent(out) :: g
    integer,intent(in) :: side
    integer :: m,n,k,i,x,y,r,s,lookup(0:side/2,0:side/2)
    if(side<6.or.mod(side,2)/=0) error stop 'L must be even and at least 6'
    g%side=side; g%sites=side**2; g%half=g%sites/2
    g%shells=(side/4+1)*((side+2)/4)
    allocate(g%a(g%half),g%b(g%half),g%sub(g%sites),g%edge(6,g%sites),g%orbit(g%half))
    allocate(g%dx(g%shells),g%dy(g%shells),g%mult(g%shells))
    k=0; lookup=0
    do m=1,side/2
      do n=0,m-1
        if(mod(m+n,2)==0) cycle
        k=k+1; lookup(m,n)=k; g%dx(k)=m; g%dy(k)=n
      end do
    end do
    if(k/=g%shells) error stop 'D4 orbit count'
    r=0; s=0; g%mult=0
    do i=1,g%sites
      x=mod(i-1,side); y=(i-1)/side
      if(mod(x+y,2)==0) then
        r=r+1; g%a(r)=i; g%sub(i)=r
      else
        s=s+1; g%b(s)=i; g%sub(i)=s
        m=min(x,side-x); n=min(y,side-y)
        k=lookup(max(m,n),min(m,n))
        g%orbit(s)=k; g%mult(k)=g%mult(k)+1
      end if
      g%edge(:,i)=[g%site(x+1,y),g%site(x,y+1),g%site(x+1,y+1),g%site(x+1,y-1),g%site(x+2,y),g%site(x,y+2)]
    end do
  end subroutine

  ! Parent coordinates are F2/xi_Gamma, F3/xi_Gamma, omega_Gamma/xi_Gamma.
  ! The h=0 boundary uses the one-sided derivative at each soft momentum.
  logical function build_state(g,p,parent,z) result(ok)
    type(lattice),intent(in) :: g
    real(dp),intent(in) :: p(:)
    logical,intent(in) :: parent
    type(state),intent(out) :: z
    integer :: r,s,k
    real(dp) :: f,b,h,ell,scale,unit,x,y,hf,hb,xi,pair,omega,v,d(3),c,u
    logical :: soft
    ok=.false.
    if(.not.all(ieee_is_finite(p))) return
    allocate(z%a(g%shells),z%da(3,g%shells)); z%da=0
    if(.not.parent) then
      if(size(p)/=g%shells-1) return
      z%a(1)=1; z%a(2:)=p; ok=.true.; return
    end if
    if(size(p)/=3) return
    f=p(1); b=p(2); h=p(3); ell=1-2*(f+b)
    if(ell<=1.e-10_dp.or.h<0.or.h>=1) return
    scale=sqrt((1-h)*(1+h))/2
    z%lambda=ell/scale; z%f2=f/scale; z%f3=b/scale
    unit=2*acos(-1._dp)/g%side; z%gap=huge(1._dp); z%a=0
    do r=0,g%side-1
      do s=0,g%side-1
        x=cos(unit*r); y=cos(unit*s)
        hf=2*(x*y-1); hb=2*(x*x+y*y-2)
        xi=1+hf*f+hb*b; pair=(x+y)/2
        soft=(r==0.and.s==0).or.(r==g%side/2.and.s==g%side/2)
        if(soft) then
          omega=h
        else
          if(xi-abs(2*scale*pair)<=1.e-12_dp) return
          omega=sqrt(xi*xi-(1-h*h)*pair*pair)
        end if
        if(omega/ell<z%gap) then
          z%gap=omega/ell; z%kx=r; z%ky=s
        end if
        v=pair/(xi+omega)
        if(soft) then
          d=[0._dp,0._dp,-v/(1+h)]
        else
          d=[-v*hf/omega,-v*hb/omega,-v*pair*pair*h/(omega*(xi+omega))]
        end if
        do k=1,g%shells
          c=cos(unit*(g%dx(k)*r+g%dy(k)*s))
          z%a(k)=z%a(k)+c*v; z%da(:,k)=z%da(:,k)+c*d
        end do
      end do
    end do
    if(z%a(1)<=0) return
    do k=g%shells,1,-1
      u=z%a(k)/z%a(1)
      z%da(:,k)=(z%da(:,k)-u*z%da(:,1))/z%a(1)
      z%a(k)=u
    end do
    ok=all(ieee_is_finite(z%a)).and.all(ieee_is_finite(z%da))
  end function
end module
