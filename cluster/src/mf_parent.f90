! Seven finite-torus Gaussian variational families. No Gutzwiller projection.
! Physical bonds counted once via +x,+y,x+y,x-y,2x,2y; J1=1.
! Parent coefficients fix a gauge/scale, and are NOT the measured contractions.
module mf_parent
 use, intrinsic :: ieee_arithmetic
 use mf_base
 implicit none
 private
 public :: covariance,allocate_cov,make_cov,response_k,vbc_number
 public :: mf_context,mf_result,init_context,evaluate,coefficients,vbc_expand,vbc_wick,old_wick, &
            export_pair_kernel,parameter_bounds
 type mf_context
   integer :: L=0,N=0,nk=0,calls=0
   real(dp) :: j2=0,j3=0,J(6)=0,last_eta=-1
   real(dp),allocatable :: ss(:,:),cc(:,:),kx(:),ky(:)
   complex(dp),allocatable :: ph9(:,:,:),ph9full(:,:,:)
   complex(dp),allocatable :: tx(:,:,:),ty(:,:,:),mx(:,:,:),my(:,:,:),t2(:,:,:),t3(:,:,:),phase(:,:)
   integer :: target(4,6),rho(2,4)
 end type
 type mf_result
   real(dp) :: energy=huge(1._dp),lambda=0,gap=0,nerr=huge(1._dp),eta=0,lc=0
   real(dp) :: Dx=0,Dy=0,number(4)=0,bond(4,6)=0,Abar(6)=0,Bbar(6)=0
   real(dp) :: soft8=0,p(5)=0,number_derivative(6)=0
   real(dp) :: ewick=0,pmin=0,pmax=0,anchor_energy(4)=0,su2_error=0
   integer :: info=0,number_iterations=0
 end type
 type covariance
   complex(dp),allocatable :: X(:,:,:),P(:,:,:),G(:,:,:),F(:,:,:),LF(:,:,:),RF(:,:,:)
   real(dp),allocatable :: w(:,:)
   real(dp) :: n=0,dn=0
 end type
contains
 subroutine init_context(c,L,j2,j3)
  type(mf_context),intent(out) :: c
  integer,intent(in) :: L
  real(dp),intent(in) :: j2,j3
  integer :: ix,iy,k,b,s,x,y,t,ddx(6),ddy(6),info
  real(dp) :: a,xx,yy,cx,cy,sx,sy
  if(L<4.or.mod(L,2)/=0) error stop 'L must be even and >=4'
  c%L=L;c%N=L*L;c%nk=(L/2)**2;c%j2=j2;c%j3=j3;c%J=[1._dp,1._dp,j2,j2,j3,j3]
  ddx=[1,0,1,1,2,0];ddy=[0,1,1,-1,0,2]
  c%rho=reshape([0,0,1,0,0,1,1,1],[2,4])
  allocate(c%ss(6,c%N),c%cc(6,c%N),c%kx(c%nk),c%ky(c%nk))
  allocate(c%tx(4,4,c%nk),c%ty(4,4,c%nk),c%mx(4,4,c%nk),c%my(4,4,c%nk), &
           c%t2(4,4,c%nk),c%t3(4,4,c%nk),c%phase(c%nk,6))
  k=0
  do ix=0,L-1; do iy=0,L-1
   k=k+1;xx=2*pi*ix/L+pi/2;yy=2*pi*iy/L+pi/2
   do b=1,6;a=xx*ddx(b)+yy*ddy(b);c%ss(b,k)=sin(a);c%cc(b,k)=cos(a);end do
  end do;end do
  c%tx=0;c%ty=0;c%mx=0;c%my=0;c%t2=0;c%t3=0;k=0
  do ix=0,L/2-1;do iy=0,L/2-1
   k=k+1;xx=2*pi*ix/L;yy=2*pi*iy/L;c%kx(k)=xx;c%ky(k)=yy
   cx=cos(xx);cy=cos(yy);sx=sin(xx);sy=sin(yy)
   do s=1,4
    x=c%rho(1,s);y=c%rho(2,s)
    c%tx(s,ieor(s-1,1)+1,k)=cx;c%ty(s,ieor(s-1,2)+1,k)=cy
    c%mx(s,ieor(s-1,1)+1,k)=cz*(-1)**x*sx
    c%my(s,ieor(s-1,2)+1,k)=cz*(-1)**y*sy
    c%t2(s,ieor(s-1,3)+1,k)=2*cx*cy
    c%t3(s,s,k)=cos(2*xx)+cos(2*yy)
   end do
   do b=1,6;c%phase(k,b)=exp(-cz*(xx*ddx(b)+yy*ddy(b)));end do
  end do;end do
  do s=1,4;do b=1,6
   c%target(s,b)=1+modulo(c%rho(1,s)+ddx(b),2)+2*modulo(c%rho(2,s)+ddy(b),2)
  end do;end do
 end subroutine

 subroutine coefficients(fam,x,z,jac)
  integer,intent(in) :: fam
  real(dp),intent(in) :: x(6)
  real(dp),intent(out) :: z(12),jac(12,6)
  real(dp) :: p2,p3,f1,f2,f3,q,s,co,s2,c2
  z=0;jac=0
  select case(fam)
  case(1)
   z(1:2)=1;z(9:12)=[-x(1),x(1),-x(2),-x(2)]
   jac(9:10,1)=[-1._dp,1._dp];jac(11:12,2)=-1
  case(2)
   z(1:6)=[1._dp,0._dp,x(1),x(1),0._dp,0._dp]
   z(7:12)=[0._dp,x(2),0._dp,0._dp,-x(3),x(3)]
   jac(3:4,1)=1;jac(8,2)=1;jac(11:12,3)=[-1._dp,1._dp]
  case(3,4)
   p2=x(1);p3=x(2);f1=x(3);f2=x(4);f3=x(5);q=x(6)
   s=sin(q/2);co=cos(q/2);s2=sin(q);c2=cos(q)
   if(fam==3) then
    z(1:6)=[s,1._dp,p2*co,-p2*co,p3*s2,0._dp]
    z(7:12)=[f1*co,0._dp,-f2*s,f2*s,f3*c2,-f3]
    jac(3:4,1)=[co,-co];jac(5,2)=s2;jac(7,3)=co;jac(9:10,4)=[-s,s];jac(11:12,5)=[c2,-1._dp]
    jac(:,6)=[co/2,0._dp,-p2*s/2,p2*s/2,p3*c2,0._dp,-f1*s/2,0._dp,-f2*co/2,f2*co/2,-f3*s2,0._dp]
   else
    z(1:6)=[s,s,p2*s2,0._dp,p3*s2,p3*s2]
    z(7:12)=[f1*co,f1*co,f2*c2,f2,f3*c2,f3*c2]
    jac(3,1)=s2;jac(5:6,2)=s2;jac(7:8,3)=co;jac(9:10,4)=[c2,1._dp];jac(11:12,5)=c2
    jac(:,6)=[co/2,co/2,p2*c2,0._dp,p3*c2,p3*c2,-f1*s/2,-f1*s/2,-f2*s2,0._dp,-f3*s2,-f3*s2]
   end if
  case default
   error stop 'invalid uniform family'
  end select
 end subroutine

 subroutine old_wick(c,z,r,gz)
  type(mf_context),intent(in) :: c
  real(dp),intent(in) :: z(12)
  type(mf_result),intent(out) :: r
  real(dp),intent(out) :: gz(12)
  real(dp) :: d(c%N),h(c%N),base(c%N),w(c%N),xi(c%N),rr,tt
  real(dp) :: lc,maxd,lo,hi,eta,cand,ff,der,a(6),b(6),occ,top(8),v,wb,wa,dd,xd,denom,dl(12),nl(12),fx,fd,w3
  integer :: k,j,iter,ii
  r=mf_result();gz=0
  do k=1,c%N;d(k)=dot_product(z(1:6),c%ss(:,k));h(k)=dot_product(z(7:12),c%cc(:,k));end do
  lc=maxval(abs(d)-h);maxd=maxval(abs(d))
  if(maxd<1e-12_dp)then;r%info=1;return;end if
  base=max(0._dp,lc+h-abs(d));lo=0;hi=max(1._dp,maxd)
  call scalar_number(hi,ff,der)
  do iter=1,50
   if(ff<=0)exit
   hi=hi*2;call scalar_number(hi,ff,der)
  end do
  if(ff>0)then;r%info=2;return;end if
  eta=min(hi*.5_dp,max(1e-10_dp,8*maxd/real(c%N,dp)**2))
  do iter=1,110
   call scalar_number(eta,ff,der)
   if(abs(ff)<3e-12_dp)exit
   if(ff>0)then;lo=eta;else;hi=eta;end if
   cand=eta-ff/der
   if(.not.(cand>lo.and.cand<hi).or..not.ieee_is_finite(cand))cand=(lo+hi)*.5_dp
   eta=cand
  end do
  if(abs(ff)>2e-8_dp.or..not.ieee_is_finite(eta))then;r%info=3;return;end if
  a=0;b=0;top=0
  do k=1,c%N
   v=base(k)+eta;xi(k)=v+abs(d(k));w(k)=sqrt(v*(v+2*abs(d(k))))
   rr=xi(k)/w(k);tt=d(k)/w(k);occ=rr-1
   if(occ>top(1))then
    top(1)=occ
    do ii=1,7
     if(top(ii)<=top(ii+1))exit
     v=top(ii+1);top(ii+1)=top(ii);top(ii)=v
    end do
   end if
   a=a+.5_dp*c%ss(:,k)*tt/c%N;b=b+.5_dp*c%cc(:,k)*occ/c%N
  end do
  r%energy=1.5_dp*sum(c%J*(b*b-a*a));r%lambda=lc+eta;r%gap=minval(w);r%nerr=abs(ff)
  r%lc=lc;r%eta=eta;r%number=1+ff;r%number_iterations=iter;r%soft8=sum(top)/c%N;r%Abar=a;r%Bbar=b
  do j=1,4;r%bond(j,:)=1.5_dp*(b*b-a*a);end do
  denom=0;nl=0
  do k=1,c%N
   w3=w(k)**3;dd=d(k)**2/w3;xd=xi(k)*d(k)/w3;denom=denom+dd
   nl(1:6)=nl(1:6)+xd*c%ss(:,k);nl(7:12)=nl(7:12)-dd*c%cc(:,k)
  end do
  if(denom<=0)then;r%info=4;return;end if
  dl=nl/denom
  do k=1,c%N
   wb=sum(c%J*b*c%cc(:,k));wa=sum(c%J*a*c%ss(:,k));w3=w(k)**3
   fx=(-wb*d(k)**2+wa*xi(k)*d(k))/w3;fd=(wb*xi(k)*d(k)-wa*xi(k)**2)/w3
   gz(1:6)=gz(1:6)+fx*dl(1:6)+fd*c%ss(:,k)
   gz(7:12)=gz(7:12)+fx*(dl(7:12)+c%cc(:,k))
  end do
  gz=1.5_dp*gz/c%N
 contains
  subroutine scalar_number(e,f,deriv)
   real(dp),intent(in) :: e
   real(dp),intent(out) :: f,deriv
   real(dp) :: zz,ww,xx,ns,ds
   integer kk
   ns=0;ds=0
   do kk=1,c%N
    zz=base(kk)+e;xx=zz+abs(d(kk));ww=sqrt(zz*(zz+2*abs(d(kk))))
    ns=ns+xx/ww;ds=ds-d(kk)**2/ww**3
   end do
   f=ns/c%N-2;deriv=ds/c%N
  end subroutine
 end subroutine

 subroutine vbc_expand(fam,x,p)
  integer,intent(in) :: fam
  real(dp),intent(in) :: x(6)
  real(dp),intent(out) :: p(5)
  select case(fam)
  case(5);p=[x(1),x(2),x(3),x(4),0._dp]
  case(6);p=[x(1),x(2),0._dp,x(3),x(3)]
  case(7);p=x(1:5)
  case default;error stop 'invalid VBC family'
  end select
 end subroutine

 subroutine allocate_cov(v,nk)
  type(covariance),intent(out) :: v
  integer,intent(in) :: nk
  allocate(v%X(4,4,nk),v%P(4,4,nk),v%G(4,4,nk),v%F(4,4,nk),v%LF(4,4,nk),v%RF(4,4,nk),v%w(4,nk))
 end subroutine

 ! X=L L^dagger, L^dagger Kminus L=diag(w/2), R=L^{-dagger}.
 ! Differentiation is by frequency SUMS, not eigenvector differences.
 subroutine response_k(LF,RF,P,w,dq,ds,dg,df)
  complex(dp),intent(in) :: LF(4,4),RF(4,4),P(4,4),dq(4,4),ds(4,4)
  real(dp),intent(in) :: w(4)
  complex(dp),intent(out) :: dg(4,4),df(4,4)
  complex(dp) y(4,4),dx(4,4),ddp(4,4)
  integer i,j
  y=.25_dp*matmul(dag(RF),matmul(dq+ds,RF))-matmul(dag(LF),matmul(dq-ds,LF))
  do j=1,4;do i=1,4;y(i,j)=2*y(i,j)/(w(i)+w(j));end do;end do
  dx=matmul(LF,matmul(y,dag(LF)))
  ddp=-4*matmul(P,matmul(dx,P));dg=.5_dp*(dx+ddp);df=.5_dp*(dx-ddp)
 end subroutine

 subroutine make_cov(c,T,S,lam,v,info)
  type(mf_context),intent(in) :: c
  complex(dp),intent(in) :: T(4,4,c%nk),S(4,4,c%nk)
  real(dp),intent(in) :: lam
  type(covariance),intent(inout) :: v
  integer,intent(out) :: info
  complex(dp) :: kp(4,4),km(4,4),kh(4,4),ki(4,4),u(4,4),vv(4,4),b(4,4),I4(4,4),zero(4,4)
  complex(dp) :: dg(4,4),df(4,4)
  real(dp) d(4),w2(4)
  integer k,j
  I4=eye4();zero=0;v%n=0;v%dn=0;info=0
  do k=1,c%nk
   kp=lam*I4+T(:,:,k)+S(:,:,k);km=lam*I4+T(:,:,k)-S(:,:,k)
   call heig(kp,d,u,info)
   if(info/=0.or.minval(d)<=0)then;info=10;return;end if
   kh=spectral(u,sqrt(d));ki=spectral(u,1/sqrt(d))
   b=matmul(kh,matmul(km,kh));call heig(b,w2,vv,info)
   if(info/=0.or.minval(w2)<=0)then;info=11;return;end if
   v%w(:,k)=sqrt(w2)
   v%X(:,:,k)=.5_dp*matmul(kh,matmul(spectral(vv,1/v%w(:,k)),kh))
   v%P(:,:,k)=.5_dp*matmul(ki,matmul(spectral(vv,v%w(:,k)),ki))
   v%X(:,:,k)=.5_dp*(v%X(:,:,k)+dag(v%X(:,:,k)));v%P(:,:,k)=.5_dp*(v%P(:,:,k)+dag(v%P(:,:,k)))
   v%G(:,:,k)=.5_dp*(v%X(:,:,k)+v%P(:,:,k)-I4);v%F(:,:,k)=.5_dp*(v%X(:,:,k)-v%P(:,:,k))
   v%LF(:,:,k)=matmul(kh,vv);v%RF(:,:,k)=matmul(ki,vv)
   do j=1,4
    v%LF(:,j,k)=v%LF(:,j,k)/sqrt(2*v%w(j,k))
    v%RF(:,j,k)=v%RF(:,j,k)*sqrt(2*v%w(j,k))
   end do
   v%n=v%n+.5_dp*trace4(v%G(:,:,k))/c%nk
   call response_k(v%LF(:,:,k),v%RF(:,:,k),v%P(:,:,k),v%w(:,k),I4,zero,dg,df)
   v%dn=v%dn+.5_dp*trace4(dg)/c%nk
  end do
 end subroutine

 subroutine vbc_number(c,T,S,v,lam,lc,eta,niter,info)
  type(mf_context),intent(inout) :: c
  complex(dp),intent(in) :: T(4,4,c%nk),S(4,4,c%nk)
  type(covariance),intent(inout) :: v
  real(dp),intent(out) :: lam,lc,eta
  integer,intent(out) :: niter,info
  complex(dp) :: u(4,4)
  real(dp) :: d(4),scale,lo,hi,cand,besterr,besteta,ff
  integer k
  lc=-huge(1._dp);info=0
  do k=1,c%nk
   call heig(T(:,:,k)-S(:,:,k),d,u,info)
   if(info/=0)return
   lc=max(lc,-minval(d))
  end do
  scale=max(1._dp,abs(lc),maxval(abs(T)),maxval(abs(S)));lo=0;hi=scale*2
  eta=16*scale/real(c%L,dp)**4
  if(c%last_eta>0)eta=c%last_eta
  eta=min(hi*.9_dp,max(eta,scale*2e-11_dp));besterr=huge(1._dp);besteta=eta
  do niter=1,65
   lam=lc+eta;call make_cov(c,T,S,lam,v,info)
   if(info/=0)then
    lo=eta;eta=.5_dp*(eta+hi);cycle
   end if
   ff=v%n-1
   if(abs(ff)<besterr)then;besterr=abs(ff);besteta=eta;end if
   if(abs(ff)<1e-11_dp)then;c%last_eta=eta;return;end if
   if(ff>0)then;lo=eta;else;hi=eta;end if
   cand=eta-ff/v%dn
   if(.not.(cand>lo.and.cand<hi).or..not.ieee_is_finite(cand))cand=.5_dp*(lo+hi)
   if(abs(cand-eta)<2e-15_dp*scale)exit
   eta=cand
  end do
  if(besterr<3e-8_dp)then
   eta=besteta;lam=lc+eta;call make_cov(c,T,S,lam,v,info);c%last_eta=eta
  else
   info=12
  end if
 end subroutine

 subroutine vbc_wick(c,p,r,gp,force_matrix)
  type(mf_context),intent(inout) :: c
  real(dp),intent(in) :: p(5)
  type(mf_result),intent(out) :: r
  real(dp),intent(out) :: gp(5)
  logical,intent(in),optional :: force_matrix
  complex(dp) :: T(4,4,c%nk),S(4,4,c%nk),gb(4,6),fb(4,6),dgb(4,6,6),dfb(4,6,6)
  complex(dp) :: dq(4,4),ds(4,4),dg(4,4),df(4,4),I4(4,4)
  type(covariance) :: v
  real(dp) dn(6),de(6),z(12),jac(12,6),xx(6),gz(12)
  real(dp) f2,f3,nu,dx,dy
  integer k,sb,b,j,tgt,info
  logical use_fast
  r=mf_result();gp=0;r%p=p;f2=p(1);f3=p(2);nu=p(3);dx=p(4);dy=p(5)
  use_fast=(abs(dx)+abs(dy)<1e-14_dp)
  if(present(force_matrix))then
   if(force_matrix)use_fast=.false.
  end if
  ! Exactly uniform boundary has vanishing d gradients by translation symmetry.
  if(use_fast)then
   xx=0;xx(1:2)=p(1:2);call coefficients(1,xx,z,jac)
   z(1)=1+nu;z(2)=1-nu;call old_wick(c,z,r,gz)
   gp(1:2)=matmul(transpose(jac(:,1:2)),gz);gp(3)=gz(1)-gz(2);gp(4:5)=0;r%p=p
   return
  end if
  T=f2*c%t2+f3*c%t3;S=(1+nu)*(c%tx+dx*c%mx)+(1-nu)*(c%ty+dy*c%my)
  call allocate_cov(v,c%nk);call vbc_number(c,T,S,v,r%lambda,r%lc,r%eta,r%number_iterations,info)
  if(info/=0)then;r%info=info;return;end if
  gb=0;fb=0;dn=0;de=0;dgb=0;dfb=0;r%number=0;I4=eye4()
  do k=1,c%nk
   do sb=1,4
    r%number(sb)=r%number(sb)+2*real(v%G(sb,sb,k),dp)/c%nk
    do b=1,6
     tgt=c%target(sb,b);gb(sb,b)=gb(sb,b)+v%G(sb,tgt,k)*c%phase(k,b)/c%nk
     fb(sb,b)=fb(sb,b)+v%F(sb,tgt,k)*c%phase(k,b)/c%nk
    end do
   end do
   do j=1,6
    dq=0;ds=0
    select case(j)
    case(1);dq=I4
    case(2);dq=c%t2(:,:,k)
    case(3);dq=c%t3(:,:,k)
    case(4);ds=c%tx(:,:,k)+dx*c%mx(:,:,k)-c%ty(:,:,k)-dy*c%my(:,:,k)
    case(5);ds=(1+nu)*c%mx(:,:,k)
    case(6);ds=(1-nu)*c%my(:,:,k)
    end select
    call response_k(v%LF(:,:,k),v%RF(:,:,k),v%P(:,:,k),v%w(:,k),dq,ds,dg,df)
    dn(j)=dn(j)+.5_dp*trace4(dg)/c%nk
    do sb=1,4;do b=1,6
     tgt=c%target(sb,b)
     dgb(sb,b,j)=dgb(sb,b,j)+dg(sb,tgt)*c%phase(k,b)/c%nk
     dfb(sb,b,j)=dfb(sb,b,j)+df(sb,tgt)*c%phase(k,b)/c%nk
    end do;end do
   end do
  end do
  r%bond=1.5_dp*(abs(gb)**2-abs(fb)**2);r%energy=0;r%Dx=0;r%Dy=0
  do sb=1,4
   r%energy=r%energy+sum(c%J*r%bond(sb,:))/4
   r%Dx=r%Dx+(-1)**c%rho(1,sb)*r%bond(sb,1)/4
   r%Dy=r%Dy+(-1)**c%rho(2,sb)*r%bond(sb,2)/4
   do j=1,6
    de(j)=de(j)+sum(3*c%J*real(conjg(gb(sb,:))*dgb(sb,:,j)-conjg(fb(sb,:))*dfb(sb,:,j),dp))/4
   end do
  end do
  gp=de(2:6)-de(1)*dn(2:6)/dn(1)
  r%gap=minval(v%w);r%nerr=maxval(abs(r%number-1));r%number_derivative=dn
  if(.not.finite_vec(gp).or..not.ieee_is_finite(r%energy))r%info=13
 end subroutine

 subroutine evaluate(c,fam,x,r,g)
  type(mf_context),intent(inout) :: c
  integer,intent(in) :: fam
  real(dp),intent(in) :: x(6)
  type(mf_result),intent(out) :: r
  real(dp),intent(out) :: g(6)
  real(dp) :: z(12),jac(12,6),gz(12),p(5),gp(5)
  c%calls=c%calls+1;g=0
  if(fam<=4)then
   call coefficients(fam,x,z,jac);call old_wick(c,z,r,gz);g=matmul(transpose(jac),gz)
  else
   call vbc_expand(fam,x,p);call vbc_wick(c,p,r,gp)
   select case(fam)
   case(5);g(1:4)=gp(1:4)
   case(6);g(1:3)=[gp(1),gp(2),gp(4)+gp(5)]
   case(7);g(1:5)=gp
   end select
  end if
  if(r%info/=0)then;r%energy=1e3_dp+sum(x*x);g=2*x;end if
 end subroutine

 subroutine parameter_bounds(fam,j2,j3,radius,zero_axes,lo,hi)
  integer,intent(in) :: fam
  real(dp),intent(in) :: j2,j3,radius
  logical,intent(in) :: zero_axes
  real(dp),intent(out) :: lo(6),hi(6)
  lo=0;hi=0;lo(1:ndim(fam))=-radius;hi(1:ndim(fam))=radius
  if(fam==3.or.fam==4)then
   lo(6)=0;if(fam==4)lo(6)=1e-4_dp
   hi(6)=pi
  end if
  if(fam==5.or.fam==7)then;lo(3)=-1;hi(3)=1;end if
  if(fam==5)then;lo(4)=0;hi(4)=1;end if
  if(fam==6)then;lo(3)=0;hi(3)=1;end if
  if(fam==7)then;lo(4:5)=0;hi(4:5)=1;end if
  if(zero_axes)then
   if(j2==0)then
    select case(fam)
    case(1,2,5,6,7);lo(1)=0;hi(1)=0
    case(3,4);lo(1)=0;hi(1)=0;lo(4)=0;hi(4)=0
    end select
   end if
   if(j3==0)then
    select case(fam)
    case(1,5,6,7);lo(2)=0;hi(2)=0
    case(2);lo(3)=0;hi(3)=0
    case(3,4);lo(2)=0;hi(2)=0;lo(5)=0;hi(5)=0
    end select
   end if
  end if
 end subroutine

 subroutine export_pair_kernel(c,fam,x,filename)
  ! Compact Fourier kernel, not a 2304x2304 redundant real-space file.
  ! For VBC: a(i,j)=eta(s_i)/nk sum_k Z(s_i,s_j;k) exp[-ik.(r_j-r_i)].
  ! Header specifies the fixed sublattice convention; no projection is evaluated.
  type(mf_context),intent(inout) :: c
  integer,intent(in) :: fam
  real(dp),intent(in) :: x(6)
  character(len=*),intent(in) :: filename
  real(dp) p(5),lam,lc,eta,xx(4),g(6)
  complex(dp) T(4,4,c%nk),S(4,4,c%nk),u(4,4),Zk(4,4)
  type(covariance) v
  type(mf_result) r
  integer iter,info,k,i,j,un
  if(fam<5) return
  call vbc_expand(fam,x,p);T=p(1)*c%t2+p(2)*c%t3
  S=(1+p(3))*(c%tx+p(4)*c%mx)+(1-p(3))*(c%ty+p(5)*c%my)
  call allocate_cov(v,c%nk);call vbc_number(c,T,S,v,lam,lc,eta,iter,info)
  if(info/=0) return
  open(newunit=un,file=filename,status='replace',action='write')
  write(un,'(A)') '# VBC squeezed pair Z=(2X-I)/(2X+I); position-gauge Fourier transform.'
  write(un,'(A)') '# a_ij=eta(si)*mean_k[Z(si,sj;k)*exp(-i*k.(rj-ri))], eta=(+,-,-,+).'
  write(un,'(A,I0,A,2ES24.15)') '# L=',c%L,' J2,J3=',c%j2,c%j3
  write(un,'(A,6ES24.15)') '# F2,F3,nu,dx,dy,lambda=',p,lam
  write(un,'(A)') 'kx,ky,s,t,real_Z,imag_Z'
  do k=1,c%nk
   call heig(v%X(:,:,k),xx,u,info);Zk=spectral(u,(2*xx-1)/(2*xx+1))
   do i=1,4;do j=1,4
    write(un,'(ES24.15,",",ES24.15,",",I0,",",I0,",",ES24.15,",",ES24.15)') &
      c%kx(k),c%ky(k),i,j,real(Zk(i,j),dp),aimag(Zk(i,j))
   end do;end do
  end do
  close(un)
 end subroutine
end module
