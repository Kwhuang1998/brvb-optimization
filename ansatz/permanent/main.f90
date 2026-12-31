program ansatz_permanent
  use rvb_scan, only: run
  implicit none
  call run(side=6,parent=.true.,loop=.false.)
end program
