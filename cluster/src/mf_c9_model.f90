module mf_c9_model
 use mf_base
 use mf_parent, only: mf_context,mf_result,init_parent=>init_context,evaluate_wick=>evaluate, &
   coefficients,vbc_expand,parameter_bounds,covariance,allocate_cov,make_cov,response_k,vbc_number
 use c9_projection, only: c9_trace
 implicit none
 private
 public :: mf_context,mf_result,init_context,evaluate,coefficients,vbc_expand,parameter_bounds
 integer,parameter :: nc=9,nm=18
 ! Central estimator: four NN bonds incident on site 5, four NNN bonds
 ! incident on site 5, two third-neighbor bonds with midpoint at site 5.
 ! Directional counts are (2,2,2,2,1,1); no all-bond weights enter energy.
 integer,parameter :: dxs(6)=[1,0,1,1,2,0],dys(6)=[0,1,1,-1,0,2],counts(6)=[2,2,2,2,1,1]
contains
 pure logical function central_bond(i,j,b) result(keep)
  integer,intent(in)::i,j,b
  integer x,y,xx,yy
  if(b<=4)then
   keep=(i==5.or.j==5)
  else
   x=mod(i-1,3);y=(i-1)/3;xx=mod(j-1,3);yy=(j-1)/3
   keep=(x+xx==2.and.y+yy==2)
  end if
 end function
 subroutine init_context(c,L,j2,j3)
  type(mf_context),intent(out)::c
  integer,intent(in)::L
  real(dp),intent(in)::j2,j3
  integer i,j,k,ix,iy,rx,ry
  real(dp) kx,ky
  call init_parent(c,L,j2,j3)
  allocate(c%ph9(nc,nc,c%nk),c%ph9full(nc,nc,c%N))
  do j=1,nc;do i=1,nc
   rx=mod(i-1,3)-mod(j-1,3);ry=(i-1)/3-(j-1)/3
   c%ph9(i,j,:)=exp(cz*(c%kx*rx+c%ky*ry))
   k=0
   do ix=0,L-1;do iy=0,L-1
    k=k+1;kx=2*pi*ix/L+pi/2;ky=2*pi*iy/L+pi/2
    c%ph9full(i,j,k)=exp(cz*(kx*rx+ky*ry))
   end do;end do
  end do;end do
 end subroutine
 subroutine build_v(n,f,dn,df,v,dv)
  complex(dp),intent(in)::n(nc,nc),f(nc,nc),dn(nc,nc,6),df(nc,nc,6)
  complex(dp),intent(out)::v(nm,nm),dv(nm,nm,6)
  integer i,j
  v=0;dv=0
  v(1:nc,1:nc)=n;v(nc+1:nm,nc+1:nm)=transpose(n)
  v(1:nc,nc+1:nm)=f;v(nc+1:nm,1:nc)=conjg(transpose(f))
  do i=1,nm;v(i,i)=v(i,i)+1;end do
  do j=1,6
   dv(1:nc,1:nc,j)=dn(:,:,j);dv(nc+1:nm,nc+1:nm,j)=transpose(dn(:,:,j))
   dv(1:nc,nc+1:nm,j)=df(:,:,j);dv(nc+1:nm,1:nc,j)=conjg(transpose(df(:,:,j)))
  end do
 end subroutine
 subroutine project_one(v,dv,jshell,factor,energy,g,corr,prob,info)
  complex(dp),intent(in)::v(nm,nm),dv(nm,nm,6)
  real(dp),intent(in)::jshell(6),factor
  real(dp),intent(out)::energy,g(6),corr(nc,nc),prob
  integer,intent(out)::info
  complex(dp)::vi(nm,nm),w(nm,nm),gw(nm,nm),gv(nm,nm)
  real(dp)::weights(nc,nc),z,logdet
  integer i,j,b,x,y,xx,yy
  vi=.5_dp*(v+conjg(transpose(v)));energy=0;g=0;prob=0;corr=0
  call zpotrf('U',nm,vi,nm,info)
  if(info/=0)then;info=20;return;end if
  logdet=0
  do i=1,nm;logdet=logdet+2*log(real(vi(i,i),dp));end do
  call zpotri('U',nm,vi,nm,info)
  if(info/=0)then;info=21;return;end if
  do j=1,nm;do i=j+1,nm;vi(i,j)=conjg(vi(j,i));end do;end do
  w=-vi;do i=1,nm;w(i,i)=w(i,i)+1;end do
  weights=0
  do i=1,nc
   x=mod(i-1,3);y=(i-1)/3
   do b=1,6
    xx=x+dxs(b);yy=y+dys(b)
    if(xx<0.or.xx>2.or.yy<0.or.yy>2)cycle
    j=1+xx+3*yy
    if(.not.central_bond(i,j,b))cycle
    weights(min(i,j),max(i,j))=weights(min(i,j),max(i,j))+factor*jshell(b)/counts(b)
   end do
  end do
  call c9_trace(w,weights,corr,z,energy,gw,info,.true.)
  if(info/=0)then;info=30+info;return;end if
  prob=exp(-logdet)*z
  gv=matmul(transpose(vi),matmul(gw,transpose(vi)))
  do i=1,6;g(i)=real(sum(gv*dv(:,:,i)),dp);end do
 end subroutine
 subroutine evaluate(c,fam,x,r,g)
  type(mf_context),intent(inout)::c
  integer,intent(in)::fam
  real(dp),intent(in)::x(6)
  type(mf_result),intent(out)::r
  real(dp),intent(out)::g(6)
  if(fam<=4)then
   call legacy_projected(c,fam,x,r,g)
  else
   c%calls=c%calls+1
   call vbc_projected(c,fam,x,r,g)
  end if
  if(r%info==0)then
   if(r%su2_error>2e-8_dp.or.r%nerr>4e-8_dp.or.r%pmin<=0)r%info=52
  end if
  if(r%info/=0)then;r%energy=1e3_dp+sum(x*x);g=2*x;end if
 end subroutine
 subroutine legacy_projected(c,fam,x,r,g)
  type(mf_context),intent(inout)::c
  integer,intent(in)::fam
  real(dp),intent(in)::x(6)
  type(mf_result),intent(out)::r
  real(dp),intent(out)::g(6)
  real(dp)::z(12),jac(12,6),dummy(6),dl(6),denom,dd(6),dh(6),dxi(6),xi,d,w,dnval(6),dfval(6),h0,small
  complex(dp)::n(nc,nc),f(nc,nc),dn(nc,nc,6),df(nc,nc,6),v(nm,nm),dv(nm,nm,6)
  real(dp)::corr(nc,nc),prob,avg(6)
  integer k,j,b,i,ix,iy,jx,jy,t,info
  call evaluate_wick(c,fam,x,r,dummy);g=0
  if(r%info/=0)return
  r%ewick=r%energy
  call coefficients(fam,x,z,jac)
  denom=0;dl=0
  do k=1,c%N
   d=dot_product(z(1:6),c%ss(:,k));h0=dot_product(z(7:12),c%cc(:,k))
   ! Retain the density solver's small positive eta separately: lambda+h-|d|
   ! loses its significant digits near a nearly cancelled soft mode.
   small=max(0._dp,r%lc+h0-abs(d))+r%eta
   xi=abs(d)+small;w=sqrt(small*(small+2*abs(d)))
   dd=matmul(c%ss(:,k),jac(1:6,:));dh=matmul(c%cc(:,k),jac(7:12,:))
   denom=denom+d*d/w**3;dl=dl+(xi*d*dd-d*d*dh)/w**3
  end do
  dl=dl/denom;n=0;f=0;dn=0;df=0
  do k=1,c%N
   d=dot_product(z(1:6),c%ss(:,k));h0=dot_product(z(7:12),c%cc(:,k))
   small=max(0._dp,r%lc+h0-abs(d))+r%eta
   xi=abs(d)+small;w=sqrt(small*(small+2*abs(d)))
   dd=matmul(c%ss(:,k),jac(1:6,:));dh=matmul(c%cc(:,k),jac(7:12,:));dxi=dl+dh
   dnval=.5_dp*(xi*d*dd-d*d*dxi)/(w**3*c%N)
   dfval=.5_dp*(xi*xi*dd-xi*d*dxi)/(w**3*c%N)
   n=n+c%ph9full(:,:,k)*(.5_dp*(xi/w-1)/c%N)
   f=f+c%ph9full(:,:,k)*(cz*.5_dp*d/w/c%N)
   do j=1,6
    dn(:,:,j)=dn(:,:,j)+c%ph9full(:,:,k)*dnval(j)
    df(:,:,j)=df(:,:,j)+c%ph9full(:,:,k)*cz*dfval(j)
   end do
  end do
  r%nerr=max(r%nerr,abs(2*real(n(1,1),dp)-1))
  call build_v(n,f,dn,df,v,dv)
  call project_one(v,dv,c%J,1._dp,r%energy,g,corr,prob,info)
  if(info/=0)then;r%info=info;return;end if
  r%pmin=prob;r%pmax=prob;r%anchor_energy=r%energy;r%su2_error=maxval(abs(f+transpose(f)))
  avg=0
  do i=1,nc
   ix=mod(i-1,3);iy=(i-1)/3
   do b=1,6
    jx=ix+dxs(b);jy=iy+dys(b)
    if(jx<0.or.jx>2.or.jy<0.or.jy>2)cycle
    t=1+jx+3*jy
    if(.not.central_bond(i,t,b))cycle
    avg(b)=avg(b)+corr(i,t)/counts(b)
   end do
  end do
  do i=1,4;r%bond(i,:)=avg;end do
  r%Dx=0;r%Dy=0
 end subroutine
 subroutine vbc_projected(c,fam,x,r,g)
  type(mf_context),intent(inout)::c
  integer,intent(in)::fam
  real(dp),intent(in)::x(6)
  type(mf_result),intent(out)::r
  real(dp),intent(out)::g(6)
  type(covariance)::cv
  complex(dp)::T(4,4,c%nk),S(4,4,c%nk),dq(4,4),ds(4,4),dg(4,4),dfk(4,4),eye(4,4)
  complex(dp)::nn(nc,nc,4),ff(nc,nc,4),dnn(nc,nc,6,4),dff(nc,nc,6,4)
  complex(dp)::v(nm,nm),dv(nm,nm,6),dnshape(nc,nc,6),dfshape(nc,nc,6),gb(4,6),fb(4,6)
  real(dp)::p(5),dnum(6),dl(5),gp(5),ga(6),corr(nc,nc),prob,e
  integer::k,a,i,j,b,tgt,sidx(nc,4),par(nc,4),ax,ay,ix,iy,jx,jy,ss,info,h
  r=mf_result();g=0;gp=0;nn=0;ff=0;dnn=0;dff=0;dnum=0;gb=0;fb=0
  call vbc_expand(fam,x,p);r%p=p
  T=p(1)*c%t2+p(2)*c%t3
  S=(1+p(3))*(c%tx+p(4)*c%mx)+(1-p(3))*(c%ty+p(5)*c%my)
  call allocate_cov(cv,c%nk)
  call vbc_number(c,T,S,cv,r%lambda,r%lc,r%eta,r%number_iterations,info)
  if(info/=0)then;r%info=info;return;end if
  eye=eye4()
  do a=1,4
   ax=mod(a-1,2);ay=(a-1)/2
   do i=1,nc
    ix=mod(i-1,3)+ax;iy=(i-1)/3+ay
    sidx(i,a)=1+mod(ix,2)+2*mod(iy,2);par(i,a)=(-1)**(ix+iy)
   end do
  end do
  do k=1,c%nk
   do ss=1,4
    r%number(ss)=r%number(ss)+2*real(cv%G(ss,ss,k),dp)/c%nk
    do b=1,6
     tgt=c%target(ss,b);gb(ss,b)=gb(ss,b)+cv%G(ss,tgt,k)*c%phase(k,b)/c%nk
     fb(ss,b)=fb(ss,b)+cv%F(ss,tgt,k)*c%phase(k,b)/c%nk
    end do
   end do
   do a=1,4;do j=1,nc;do i=1,nc
    nn(i,j,a)=nn(i,j,a)+cv%G(sidx(i,a),sidx(j,a),k)*c%ph9(i,j,k)/c%nk
    ff(i,j,a)=ff(i,j,a)+par(i,a)*cv%F(sidx(i,a),sidx(j,a),k)*c%ph9(i,j,k)/c%nk
   end do;end do;end do
   do h=1,6
    dq=0;ds=0
    select case(h)
    case(1);dq=eye
    case(2);dq=c%t2(:,:,k)
    case(3);dq=c%t3(:,:,k)
    case(4);ds=c%tx(:,:,k)+p(4)*c%mx(:,:,k)-c%ty(:,:,k)-p(5)*c%my(:,:,k)
    case(5);ds=(1+p(3))*c%mx(:,:,k)
    case(6);ds=(1-p(3))*c%my(:,:,k)
    end select
    call response_k(cv%LF(:,:,k),cv%RF(:,:,k),cv%P(:,:,k),cv%w(:,k),dq,ds,dg,dfk)
    dnum(h)=dnum(h)+.5_dp*trace4(dg)/c%nk
    do a=1,4;do j=1,nc;do i=1,nc
     dnn(i,j,h,a)=dnn(i,j,h,a)+dg(sidx(i,a),sidx(j,a))*c%ph9(i,j,k)/c%nk
     dff(i,j,h,a)=dff(i,j,h,a)+par(i,a)*dfk(sidx(i,a),sidx(j,a))*c%ph9(i,j,k)/c%nk
    end do;end do;end do
   end do
  end do
  r%ewick=0
  do ss=1,4;r%ewick=r%ewick+sum(c%J*1.5_dp*(abs(gb(ss,:))**2-abs(fb(ss,:))**2))/4;end do
  r%nerr=maxval(abs(r%number-1));r%gap=minval(cv%w);r%number_derivative=dnum
  dl=-dnum(2:6)/dnum(1);r%energy=0;r%bond=0;r%pmin=huge(1._dp);r%pmax=0
  do a=1,4
   dnshape=0;dfshape=0
   do h=1,5
    dnshape(:,:,h)=dnn(:,:,h+1,a)+dl(h)*dnn(:,:,1,a)
    dfshape(:,:,h)=dff(:,:,h+1,a)+dl(h)*dff(:,:,1,a)
   end do
   call build_v(nn(:,:,a),ff(:,:,a),dnshape,dfshape,v,dv)
   call project_one(v,dv,c%J,.25_dp,e,ga,corr,prob,info)
   if(info/=0)then;r%info=info;return;end if
   r%energy=r%energy+e;gp=gp+ga(1:5);r%anchor_energy(a)=4*e
   r%pmin=min(r%pmin,prob);r%pmax=max(r%pmax,prob)
   r%su2_error=max(r%su2_error,maxval(abs(ff(:,:,a)+transpose(ff(:,:,a)))))
   do i=1,nc
    ix=mod(i-1,3);iy=(i-1)/3
    do b=1,6
     jx=ix+dxs(b);jy=iy+dys(b)
     if(jx<0.or.jx>2.or.jy<0.or.jy>2)cycle
     tgt=1+jx+3*jy
     if(.not.central_bond(i,tgt,b))cycle
     ss=sidx(i,a);r%bond(ss,b)=r%bond(ss,b)+corr(i,tgt)/counts(b)
    end do
   end do
  end do
  r%Dx=0;r%Dy=0
  do ss=1,4
   r%Dx=r%Dx+(-1)**c%rho(1,ss)*r%bond(ss,1)/4
   r%Dy=r%Dy+(-1)**c%rho(2,ss)*r%bond(ss,2)/4
  end do
  select case(fam)
  case(5);g(1:4)=gp(1:4)
  case(6);g(1:3)=[gp(1),gp(2),gp(4)+gp(5)]
  case(7);g(1:5)=gp
  end select
  if(.not.finite_vec(g))r%info=51
 end subroutine
end module
