program ansatz_loopgas
  use rvb_scan, only: run
  implicit none
  call run(side=LBOX,parent=.true.,loop=.true.)
end program
