program test_kernel
  use square_opt
  implicit none
  type(mesh_t)::mesh
  type(settings_t)::opt
  type(obs_t)::o,op,om,o2
  type(result_t)::r
  type(rng_t)::rng
  real(dp)::x(nv),xp(nv),xm(nv),x2(nv),gr(nv),gt(nv),fd(nv),lo(nv),hi(nv)
  real(dp)::a(nb),b(nb),da(nb,nv),db(nb,nv),err,rec,ef,h
  logical::ok,active(nv)
  integer::fam,j,i,mode
  call make_mesh(mesh,20,0.0_dp);call init_rng(rng,123_int64)
  h=2.e-6_dp
  do fam=1,4
    x=[0.42_dp,0.27_dp,0.32_dp,0.16_dp,0.12_dp,0.731_dp,-8.0_dp]
    call canonical_x(fam,x,opt);call repair_number(mesh,fam,x,ok)
    if(.not.ok)error stop 'number inversion failed'
    do mode=0,1
      call bounds(fam,opt,lo,hi,active,mode==1)
      call evaluate(mesh,fam,x,0.4_dp,0.2_dp,10.0_dp,mode==1,o,gr,ok)
      if(.not.ok)error stop 'evaluate failed'
      fd=0
      do j=1,nv
        if(.not.active(j))cycle
        xp=x;xm=x;xp(j)=xp(j)+h;xm(j)=xm(j)-h
        call evaluate(mesh,fam,xp,0.4_dp,0.2_dp,10.0_dp,mode==1,op,gt,ok)
        call evaluate(mesh,fam,xm,0.4_dp,0.2_dp,10.0_dp,mode==1,om,gt,ok)
        fd(j)=(op%objective-om%objective)/(2*h)
      end do
      err=maxval(abs(pack(fd-gr,active)))/max(1.0_dp,maxval(abs(pack(gr,active))))
      write(*,'(A,I1,A,I1,A,ES12.4)')'gradient family=',fam,' exact=',mode,' relerr=',err
      if(err>1.e-5_dp)error stop 'analytic gradient test failed'
    end do
    rec=0
    do i=1,nb
      ef=bond_energy_recursive(o%abar(i),o%bbar(i),o%number)
      err=abs(ef-1.5_dp*(o%bbar(i)**2-o%abar(i)**2))
      if(err>1.e-12_dp)error stop 'recursive Wick mismatch'
    end do
    if(abs(o%number-1)>1.e-10_dp)error stop 'number mismatch'
  end do
  x=[0.0_dp,0.0_dp,0.0_dp,0.23_dp,0.12_dp,1.0_dp,-8.0_dp]
  call evaluate(mesh,1,x,0.4_dp,0.2_dp,0.0_dp,.true.,o,gr,ok)
  x2=x;call evaluate(mesh,3,x2,0.4_dp,0.2_dp,0.0_dp,.true.,o2,gt,ok)
  if(abs(o%e-o2%e)>1.e-11_dp)error stop 'axial/neel endpoint mismatch'
  x2=x;call evaluate(mesh,4,x2,0.4_dp,0.2_dp,0.0_dp,.true.,o2,gt,ok)
  if(abs(o%e-o2%e)>1.e-11_dp)error stop 'diagonal/neel endpoint mismatch'
  x=[0.62_dp,0.0_dp,0.17_dp,0.0_dp,0.12_dp,0.0_dp,-8.0_dp]
  call evaluate(mesh,2,x,0.4_dp,0.2_dp,0.0_dp,.true.,o,gr,ok)
  x2=x;call evaluate(mesh,3,x2,0.4_dp,0.2_dp,0.0_dp,.true.,o2,gt,ok)
  if(abs(o%e-o2%e)>1.e-11_dp)error stop 'axial/stripe endpoint mismatch'
  write(*,*)'PASS: 8 gradient checks, 24 Wick checks, number solves and 3 endpoint identities.'
end program
