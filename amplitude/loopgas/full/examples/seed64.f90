! Synthetic seed for the integration test. One value per i<j, in row-major order.
program seed64
  use iso_fortran_env, only: dp=>real64
  implicit none
  integer :: i,j,dx,dy
  real(dp) :: v
  print '(i0)',64
  do i=0,63
    do j=i+1,63
      dx=abs(mod(j,8)-mod(i,8)); dx=min(dx,8-dx)
      dy=abs(j/8-i/8); dy=min(dy,8-dy)
      v=merge(1._dp,.002_dp,mod(dx+dy,2)==1)
      v=v*(1+.02_dp*sin(real(11*i+5*j,dp)))/(dx*dx+dy*dy)
      print '(es26.17e3)',(-1)**(mod(i,8)+i/8)*v
    end do
  end do
end program
