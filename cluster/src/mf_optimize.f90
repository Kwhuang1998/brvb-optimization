module mf_optimize
 use mf_base
 use mf_c9_model
 use, intrinsic :: ieee_arithmetic
 implicit none
 private
 public :: bfgs_minimize,projected_gradient,rng_uniform,make_seeds,opt_result
 type opt_result
   real(dp) :: x(6)=0,g(6)=0,pg=huge(1._dp)
   type(mf_result) :: mf=mf_result()
   integer :: iterations=0,evaluations=0,status=0
   ! status: 0 gradient converged; 1 maxiter; 2 line search stalled; 3 bad initial state.
 end type
contains
 real(dp) function rng_uniform(state) result(u)
  integer(int64),intent(inout) :: state
  state=modulo(16807_int64*state,2147483647_int64)
  if(state==0)state=1
  u=real(state,dp)/2147483647._dp
 end function

 function projected_gradient(x,g,lo,hi) result(pg)
  real(dp),intent(in) :: x(6),g(6),lo(6),hi(6)
  real(dp) pg(6)
  integer i
  pg=g
  do i=1,6
   if(hi(i)==lo(i).or.(x(i)<=lo(i)+1e-9_dp.and.g(i)>0).or.(x(i)>=hi(i)-1e-9_dp.and.g(i)<0))pg(i)=0
  end do
 end function

 subroutine bfgs_minimize(c,fam,x0,lo,hi,maxiter,gtol,result)
  type(mf_context),intent(inout) :: c
  integer,intent(in) :: fam,maxiter
  real(dp),intent(in) :: x0(6),lo(6),hi(6),gtol
  type(opt_result),intent(out) :: result
  real(dp) x(6),xn(6),g(6),gn(6),pg(6),dir(6),H(6,6),Id(6,6),s(6),y(6),Hy(6)
  real(dp) amax,alpha,gd,ys,yHy,descent,ftest,scale,ediff
  type(mf_result) r,rn
  integer iter,ls,i,j,reset,ncall,small
  logical accepted
  x=max(lo,min(hi,x0));Id=0
  do i=1,6;Id(i,i)=1;end do
  H=Id;ncall=c%calls;small=0
  call evaluate(c,fam,x,r,g)
  if(r%info/=0)then
   result%status=3;result%x=x;result%mf=r;result%g=g;result%evaluations=c%calls-ncall;return
  end if
  result%status=1
  do iter=0,maxiter
   pg=projected_gradient(x,g,lo,hi)
   if(maxval(abs(pg))<gtol)then;result%status=0;exit;end if
   if(iter==maxiter)exit
   accepted=.false.
   do reset=0,1
    if(reset==1)H=Id
    dir=-matmul(H,pg)
    do i=1,6
     if(hi(i)==lo(i).or.(x(i)<=lo(i)+1e-10_dp.and.dir(i)<0).or.(x(i)>=hi(i)-1e-10_dp.and.dir(i)>0))dir(i)=0
    end do
    gd=dot_product(g,dir)
    if(gd>=-1e-12_dp*max(1e-12_dp,sum(pg*pg)))then;H=Id;dir=-pg;gd=-sum(pg*pg);end if
    amax=1
    do i=1,6
     if(dir(i)>0)amax=min(amax,(hi(i)-x(i))/dir(i))
     if(dir(i)<0)amax=min(amax,(lo(i)-x(i))/dir(i))
    end do
    alpha=min(1._dp,max(0._dp,amax))
    do ls=1,32
     xn=max(lo,min(hi,x+alpha*dir))
     if(maxval(abs(xn-x))<2e-14_dp)exit
     call evaluate(c,fam,xn,rn,gn)
     ftest=r%energy+1e-4_dp*dot_product(g,xn-x)
     if(rn%info==0.and.rn%energy<=ftest+5e-14_dp)then;accepted=.true.;exit;end if
     alpha=alpha*.5_dp
    end do
    if(accepted)exit
   end do
   if(.not.accepted)then;result%status=2;exit;end if
   s=xn-x;y=gn-g;ys=dot_product(y,s)
   if(ys>1e-12_dp*sqrt(max(0._dp,sum(y*y)*sum(s*s))))then
    Hy=matmul(H,y);yHy=dot_product(y,Hy)
    do i=1,6;do j=1,6
     H(i,j)=H(i,j)+(ys+yHy)/(ys*ys)*s(i)*s(j)-(Hy(i)*s(j)+s(i)*Hy(j))/ys
    end do;end do
    H=.5_dp*(H+transpose(H))
    if(maxval(abs(H))>1e10_dp)H=Id
   else
    H=Id
   end if
   ediff=abs(rn%energy-r%energy)
   if(ediff<3e-13_dp)then;small=small+1;else;small=0;end if
   x=xn;g=gn;r=rn
   if(small>=8)then
    result%status=2;exit
   end if
  end do
  ! Verify the saved minimum by evaluating its parameters again. Never accept
  ! a cached, irreproducible low energy as an optimization result.
  call evaluate(c,fam,x,rn,gn)
  if(rn%info/=0)error stop 'Final optimizer state failed re-evaluation'
  if(abs(rn%energy-r%energy)>1e-8_dp)error stop 'Final optimizer energy is not reproducible'
  r=rn;g=gn
  result%x=x;result%g=g;result%mf=r;result%pg=maxval(abs(projected_gradient(x,g,lo,hi)))
  result%iterations=iter;result%evaluations=c%calls-ncall
  if(result%pg<gtol)result%status=0
 end subroutine

 subroutine make_seeds(c,fam,nrandom,state,prior,seeds,nseed)
  type(mf_context),intent(in) :: c
  integer,intent(in) :: fam,nrandom
  integer(int64),intent(inout) :: state
  type(opt_result),intent(in) :: prior(7)
  real(dp),intent(out) :: seeds(6,100)
  integer,intent(out) :: nseed
  real(dp) a,b,f2,f3,qc,qs(6),tmp(6),pp(5)
  integer i,j,s2,s3
  seeds=0;nseed=0;a=c%j2;b=c%j3
  f2=prior(1)%x(1);f3=prior(1)%x(2)
  select case(fam)
  case(1)
   do s2=-1,1,2;do s3=-1,1,2
    nseed=nseed+1;seeds(1:2,nseed)=[s2*.7_dp*a,s3*.6_dp*b]
   end do;end do
   nseed=nseed+1
  case(2)
   do s2=-1,1,2;do s3=-1,1,2
    nseed=nseed+1;seeds(1:3,nseed)=[.8_dp*a,s2*.6_dp,s3*.5_dp*b]
   end do;end do
   nseed=nseed+1;seeds(1:3,nseed)=[-.8_dp*a,.6_dp,.5_dp*b]
   nseed=nseed+1
  case(3,4)
   qc=pi
   if(fam==3.and.b>0)qc=acos(max(-1._dp,min(1._dp,(2*a-1)/(4*b))))
   if(fam==4.and.a+2*b>0)qc=acos(max(-1._dp,min(1._dp,-1/(2*(a+2*b)))))
   qs=[pi,pi*.98_dp,pi*.75_dp,pi*.5_dp,pi*.25_dp,qc]
   do i=1,6
    nseed=nseed+1;seeds(:,nseed)=[.7_dp*a,.5_dp*b,.5_dp,.6_dp*a,.5_dp*b,qs(i)]
   end do
   nseed=nseed+1;seeds(:,nseed)=[0._dp,0._dp,0._dp,f2,f3,pi]
   if(fam==3)then
    nseed=nseed+1;seeds(:,nseed)=[prior(2)%x(1),0._dp,prior(2)%x(2),0._dp,prior(2)%x(3),0._dp]
   end if
  case(5)
   nseed=8
   seeds(1:4,1)=[f2,f3,0._dp,0._dp]
   seeds(1:4,2)=[f2,f3,.2_dp,.15_dp]
   seeds(1:4,3)=[f2,f3,.2_dp,.4_dp]
   seeds(1:4,4)=[f2,f3,.5_dp,.9_dp]
   seeds(1:4,5)=[0._dp,0._dp,1._dp,1._dp]
   seeds(1:4,6)=[-.2_dp,.1_dp,-.2_dp,.5_dp]
   seeds(1:4,7)=[.2_dp,-.15_dp,.3_dp,.6_dp]
   seeds(1:4,8)=[.5_dp,-.3_dp,-.4_dp,.8_dp]
  case(6)
   nseed=8
   seeds(1:3,1)=[f2,f3,0._dp];seeds(1:3,2)=[f2,f3,.1_dp]
   seeds(1:3,3)=[f2,f3,.35_dp];seeds(1:3,4)=[f2,f3,.7_dp]
   seeds(1:3,5)=[0._dp,0._dp,1._dp];seeds(1:3,6)=[-.2_dp,.1_dp,.5_dp]
   seeds(1:3,7)=[.2_dp,-.15_dp,.6_dp];seeds(1:3,8)=[.5_dp,-.3_dp,.8_dp]
  case(7)
   nseed=8
   seeds(1:5,1)=[f2,f3,0._dp,0._dp,0._dp]
   seeds(1:5,2)=[f2,f3,.2_dp,.3_dp,.7_dp]
   seeds(1:5,3)=[f2,f3,-.3_dp,.8_dp,.4_dp]
   seeds(1:5,4)=[0._dp,0._dp,0._dp,1._dp,1._dp]
   seeds(1:5,5)=[-.2_dp,.1_dp,.2_dp,.5_dp,.7_dp]
   seeds(1:5,6)=[.2_dp,-.15_dp,-.2_dp,.6_dp,.3_dp]
   call vbc_expand(5,prior(5)%x,pp);seeds(1:5,7)=pp
   call vbc_expand(6,prior(6)%x,pp);seeds(1:5,8)=pp
  end select
  do i=1,nrandom
   nseed=nseed+1;tmp=0
   do j=1,ndim(fam);tmp(j)=2*rng_uniform(state)-1;end do
   select case(fam)
   case(1);tmp(1:2)=tmp(1:2)*[max(.1_dp,a),max(.1_dp,b)]
   case(2);tmp(1:3)=tmp(1:3)*[max(.1_dp,a),1._dp,max(.1_dp,b)]
   case(3,4)
    tmp(1:5)=tmp(1:5)*[max(.1_dp,a),max(.1_dp,b),1._dp,max(.1_dp,a),max(.1_dp,b)]
    tmp(6)=.05_dp+(pi-.05_dp)*rng_uniform(state)
   case(5);tmp(1:2)=tmp(1:2)*.5_dp;tmp(3)=tmp(3)*.8_dp;tmp(4)=.05_dp+.9_dp*rng_uniform(state)
   case(6);tmp(1:2)=tmp(1:2)*.5_dp;tmp(3)=.05_dp+.9_dp*rng_uniform(state)
   case(7)
    tmp(1:2)=tmp(1:2)*.5_dp;tmp(3)=tmp(3)*.8_dp
    tmp(4)=.05_dp+.9_dp*rng_uniform(state);tmp(5)=.05_dp+.9_dp*rng_uniform(state)
   end select
   seeds(:,nseed)=tmp
  end do
 end subroutine
end module
