program amplitude_permanent
  use rvb_scan, only: run
  implicit none
  call run(side=6,parent=.false.,loop=.false.)
end program
