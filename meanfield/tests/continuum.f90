program check_continuum
  use square_base, only: dp
  use continuum_wick
  implicit none
  real(dp),parameter :: energy(*)=[-.8315183340810848_dp,-.7042053285909878_dp,-.6853102498730015_dp,-.7684484888016647_dp]
  real(dp),parameter :: n0(*)=[0._dp,.3912263579385178_dp,.2929772842420153_dp,.6034629523680862_dp]
  integer :: f,i,fam,order,info
  real(dp) :: t(6),obs(11),j2,j3,err
  open(newunit=f,file='configs/continuum.in',status='old')
  read(f,*)
  err=0
  do i=1,4
    read(f,*) fam,j2,j3,order,t
    if(fam/=i) error stop 'Reference order'
    call continuum_energy(fam,t,j2,j3,order,obs,info)
    if(info/=0) error stop 'Continuum density solve'
    err=max(err,abs(obs(1)-energy(i)),abs(obs(2)-n0(i)),abs(obs(3)),abs(obs(9)))
  end do
  close(f)
  print '(a,es12.5)','Four continuum families: maximum absolute error ',err
  if(err>1.e-8_dp) error stop 'Continuum regression'
end program
