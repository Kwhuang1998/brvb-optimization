! MT19937-64 stream. BIT operations implement the twist/temper steps.
! Multiplication in the seed recurrence wraps modulo 2**64 (-fwrapv).
module random_stream
  use rvb_model, only: dp,i8
  implicit none
  private
  public :: stream
  type stream
    integer(i8) :: buf(0:311)
    integer :: pos=312
  contains
    procedure :: seed
    procedure :: next
    procedure :: uniform
    procedure :: pick
  end type
contains
  subroutine seed(self,v)
    class(stream),intent(out) :: self
    integer(i8),intent(in) :: v
    integer :: i
    integer(i8) :: a
    self%buf(0)=v
    do i=1,311
      a=self%buf(i-1)
      self%buf(i)=6364136223846793005_i8*ieor(a,shiftr(a,62))+i
    end do
  end subroutine

  integer(i8) function next(self) result(v)
    class(stream),intent(inout) :: self
    integer(i8),parameter :: low=int(z'7FFFFFFF',i8), twist=int(z'B5026F5AA96619E9',i8)
    integer :: j
    if(self%pos==312) then
      do j=0,311
        v=ior(iand(self%buf(j),not(low)),iand(self%buf(mod(j+1,312)),low))
        self%buf(j)=ieor(self%buf(mod(j+156,312)),shiftr(v,1))
        if(btest(v,0)) self%buf(j)=ieor(self%buf(j),twist)
      end do
      self%pos=0
    end if
    v=self%buf(self%pos); self%pos=self%pos+1
    v=ieor(v,iand(shiftr(v,29),int(z'5555555555555555',i8)))
    v=ieor(v,iand(shiftl(v,17),int(z'71D67FFFEDA60000',i8)))
    v=ieor(v,iand(shiftl(v,37),int(z'FFF7EEE000000000',i8)))
    v=ieor(v,shiftr(v,43))
  end function

  real(dp) function uniform(self)
    class(stream),intent(inout) :: self
    uniform=real(shiftr(self%next(),11),dp)*2._dp**(-53)
  end function

  ! Draw an unbiased index in [1,n] using the low bits.
  integer function pick(self,n)
    class(stream),intent(inout) :: self
    integer,intent(in) :: n
    integer :: width
    width=bit_size(n)-leadz(n-1)
    do
      pick=int(ibits(self%next(),0,width))+1
      if(pick<=n) exit
    end do
  end function
end module
