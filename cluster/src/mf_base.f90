module mf_base
  use iso_fortran_env, only: dp=>real64, int64
  use, intrinsic :: ieee_arithmetic
  implicit none
  private
  public :: dp,int64,pi,cz,eye4,dag,spectral,heig,trace4,finite_vec,family_name,ndim
  real(dp),parameter :: pi=acos(-1._dp)
  complex(dp),parameter :: cz=(0._dp,1._dp)
  character(len=12),parameter :: family_name(7)=[character(len=12) :: &
      'neel','stripe','axial','diagonal','columnar','plaquette','mixed']
  integer,parameter :: ndim(7)=[2,3,6,6,4,3,5]
contains
  function eye4() result(a)
    complex(dp) :: a(4,4)
    integer i
    a=0; do i=1,4; a(i,i)=1; end do
  end function
  function dag(a) result(b)
    complex(dp),intent(in) :: a(4,4)
    complex(dp) :: b(4,4)
    b=conjg(transpose(a))
  end function
  function spectral(u,d) result(a)
    complex(dp),intent(in) :: u(4,4)
    real(dp),intent(in) :: d(4)
    complex(dp) :: a(4,4),v(4,4)
    integer j
    do j=1,4;v(:,j)=u(:,j)*d(j);end do
    a=matmul(v,dag(u))
  end function
  subroutine heig(a,d,u,info)
    complex(dp),intent(in) :: a(4,4)
    real(dp),intent(out) :: d(4)
    complex(dp),intent(out) :: u(4,4)
    integer,intent(out) :: info
    complex(dp) work(128)
    real(dp) rwork(32)
    u=.5_dp*(a+dag(a))
    call zheev('V','U',4,u,4,d,work,size(work),rwork,info)
  end subroutine
  real(dp) function trace4(a)
    complex(dp),intent(in) :: a(4,4)
    integer i
    trace4=0
    do i=1,4; trace4=trace4+real(a(i,i),dp);end do
  end function
  logical function finite_vec(a)
    real(dp),intent(in) :: a(:)
    finite_vec=all(ieee_is_finite(a))
  end function
end module
