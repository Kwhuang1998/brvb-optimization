program amplitude_loopgas
  use rvb_scan, only: run
  implicit none
  call run(side=LBOX,parent=.false.,loop=.true.)
end program
