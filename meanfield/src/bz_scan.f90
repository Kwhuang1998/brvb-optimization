! Read one set of trial parameters per row and evaluate the continuum
! energy. A positive iteration limit requests a bound-constrained local fit.
program bz_scan
  use square_base, only: dp,names,settings_t,bounds,canonical_x,ieee_is_finite
  use continuum_wick
  implicit none
  character(2048) :: path,arg,line
  integer :: f,ios,cut,family,order,limit,iterations,info
  real(dp) :: j2,j3,x(6),obs(11)
  if(command_argument_count()<1.or.command_argument_count()>2) error stop 'bz_scan INPUT [iterations]'
  call get_command_argument(1,path)
  limit=0
  if(command_argument_count()==2) then
    call get_command_argument(2,arg); read(arg,*) limit
    if(limit<0) error stop 'Negative iteration limit'
  end if
  open(newunit=f,file=path,status='old',action='read')
  print '(a)','family,J2,J3,order,E_wick,n0,number_error,eta,lambda_edge,kx_pi,ky_pi,capacity,area_error,gap,soft_count,'// &
    'P2,P3,F1,F2,F3,q_parameter_pi,updates,status'
  do
    read(f,'(a)',iostat=ios) line
    if(is_iostat_end(ios)) exit
    if(ios/=0) error stop 'Could not read input'
    cut=index(line,'#')
    if(cut>0) line(cut:)=' '
    if(len_trim(line)==0) cycle
    read(line,*,iostat=ios) family,j2,j3,order,x
    if(ios/=0) error stop 'Expected family J2 J3 order P2 P3 F1 F2 F3 q_over_pi'
    if(family<1.or.family>4.or.order<4.or.order>512) error stop 'Invalid family or quadrature order'
    if(.not.all(ieee_is_finite([j2,j3,x]))) error stop 'Nonfinite input'
    iterations=0
    if(limit==0) then
      call continuum_energy(family,x,j2,j3,order,obs,info)
      if(info/=0) error stop 'Could not evaluate this parent state'
      info=-1
    else
      call refine()
    end if
    print '(*(g0,:,","))',trim(names(family)),j2,j3,order,obs,x,iterations,info
  end do
  close(f)
contains
  subroutine refine()
    type(settings_t) :: opt
    real(dp) :: lo(7),hi(7),p(7),identity(6,6),inv(6,6),b(6,6),gradient(6),prev(6),direction(6),s(6),y(6)
    real(dp) :: step,trial(6),r(11),t,h,ys
    integer :: i,j,code,ls
    logical :: active(7),free(6),accepted
    call bounds(family,opt,lo,hi,active,.true.)
    p=[x,0._dp]; call canonical_x(family,p,opt); x=p(:6)
    call continuum_energy(family,x,j2,j3,order,obs,code)
    if(code/=0) error stop 'Invalid initial state for continuum fit'
    identity=0
    do i=1,6
      identity(i,i)=1
    end do
    inv=identity; info=1
    do while(iterations<limit)
      gradient=0
      do i=1,6
        if(.not.active(i)) cycle
        h=merge(2.e-7_dp,-2.e-7_dp,x(i)+2.e-7_dp<=hi(i))
        trial=x; trial(i)=x(i)+h
        call continuum_energy(family,trial,j2,j3,order,r,code)
        if(code/=0) then
          info=3; return
        end if
        gradient(i)=(r(1)-obs(1))/h
      end do
      free=active(:6).and..not.((x<=lo(:6).and.gradient>0).or.(x>=hi(:6).and.gradient<0))
      if(maxval(abs(gradient),mask=free)<2.e-7_dp) then
        info=0; return
      end if
      if(iterations>0) then
        y=gradient-prev; ys=dot_product(y,s)
        if(ys>1.e-14_dp) then
          do j=1,6
            b(:,j)=identity(:,j)-s*y(j)/ys
          end do
          inv=matmul(matmul(b,inv),transpose(b))
          do j=1,6
            inv(:,j)=inv(:,j)+s*s(j)/ys
          end do
        end if
      end if
      direction=-matmul(inv,merge(gradient,0._dp,free))
      where(.not.free) direction=0
      step=1; accepted=.false.
      do ls=1,28
        trial=max(lo(:6),min(hi(:6),x+step*direction))
        s=trial-x; t=dot_product(gradient,s)
        if(t<0) then
          call continuum_energy(family,trial,j2,j3,order,r,code)
          if(code==0.and.r(1)<=obs(1)+1.e-4_dp*t) then
            accepted=.true.; exit
          end if
        end if
        step=step/2
      end do
      if(.not.accepted) then
        info=2; return
      end if
      x=trial; obs=r; prev=gradient; iterations=iterations+1
    end do
  end subroutine
end program
