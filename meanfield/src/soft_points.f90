! Locate the maxima of Delta(k)-beta(k). Inversion supplies the other
! sign of Delta. All distances are periodic in both reciprocal directions.
module soft_points
  use square_base, only: dp,pi,nb,dx,dy
  implicit none
  private
  integer,parameter,public :: max_peaks=64, max_vertices=96
  real(dp),parameter,public :: period=2*pi
  type,public :: peak
    real(dp) :: k(2),height
  end type
  public :: locate, cell, harmonics
contains
  pure function wrap(k) result(q)
    real(dp),intent(in) :: k(2)
    real(dp) :: q(2)
    q=k-period*anint(k/period)
  end function

  pure subroutine harmonics(k,s,c)
    real(dp),intent(in) :: k(2)
    real(dp),intent(out) :: s(nb),c(nb)
    real(dp) :: x,y,u,v
    x=sin(k(1)); y=sin(k(2)); u=cos(k(1)); v=cos(k(2))
    s=[x,y,x*v+u*y,x*v-u*y,2*x*u,2*y*v]
    c=[u,v,u*v-x*y,u*v+x*y,u*u-x*x,v*v-y*y]
  end subroutine

  pure real(dp) function height(a,b,k)
    real(dp),intent(in) :: a(nb),b(nb),k(2)
    real(dp) :: s(nb),c(nb)
    call harmonics(k,s,c)
    height=2*(dot_product(a,s)-dot_product(b,c))
  end function

  pure subroutine derivatives(a,b,k,val,grad,xx,xy,yy)
    real(dp),intent(in) :: a(nb),b(nb),k(2)
    real(dp),intent(out) :: val,grad(2),xx,xy,yy
    real(dp) :: s(nb),c(nb),z(nb),zp(nb)
    call harmonics(k,s,c)
    z=2*(a*s-b*c); zp=2*(a*c+b*s)
    val=sum(z); grad=[sum(dx*zp),sum(dy*zp)]
    xx=-sum(dx*dx*z); xy=-sum(dx*dy*z); yy=-sum(dy*dy*z)
  end subroutine

  function ascend(a,b,k0) result(p)
    real(dp),intent(in) :: a(nb),b(nb),k0(2)
    type(peak) :: p
    real(dp) :: k(2),g(2),d(2),f,xx,xy,yy,det,size_d,t
    integer :: it
    k=k0
    do it=1,80
      call derivatives(a,b,k,f,g,xx,xy,yy)
      if(dot_product(g,g)<1.e-25_dp) exit
      det=xx*yy-xy*xy
      if(xx<0.and.yy<0.and.det>1.e-14_dp) then
        d=[-yy*g(1)+xy*g(2),xy*g(1)-xx*g(2)]/det
      else
        d=g/max(1._dp,abs(xx)+abs(yy)+2*abs(xy))
      end if
      size_d=norm2(d)
      if(size_d>.45_dp) d=d*(.45_dp/size_d)
      t=1
      do while(t>1.e-7_dp)
        if(height(a,b,k+t*d)>=f-4.e-15_dp*(1+abs(f))) exit
        t=t/2
      end do
      if(t<=1.e-7_dp) exit
      k=wrap(k+t*d)
      if(t*size_d<1.e-13_dp) exit
    end do
    p=peak(wrap(k),height(a,b,k))
  end function

  subroutine insert(peaks,n,p)
    type(peak),intent(inout) :: peaks(:)
    integer,intent(inout) :: n
    type(peak),intent(in) :: p
    integer :: i
    do i=1,n
      if(norm2(wrap(peaks(i)%k-p%k))<1.e-6_dp) then
        if(p%height>peaks(i)%height) peaks(i)=p
        return
      end if
    end do
    if(n>=size(peaks)) error stop 'Too many soft points or a degenerate manifold'
    n=n+1; peaks(n)=p
  end subroutine

  subroutine locate(family,a,b,peaks,np,nc)
    integer,intent(in) :: family
    real(dp),intent(in) :: a(nb),b(nb)
    type(peak),intent(out) :: peaks(:)
    integer,intent(out) :: np,nc
    integer,parameter :: ng=22
    integer :: i,j,u,v,r,s
    real(dp) :: grid(0:ng-1,0:ng-1),p,t,h,det,x
    type(peak) :: tmp
    logical :: seed
    np=0
    if(family==2) then
      ! On the stripe chart the maximization is quadratic in sin(kx),cos(ky).
      p=a(3); t=b(2); h=4*b(6)
      do i=-1,1,2
        x=real(i,dp)
        call stripe(x,-1._dp); call stripe(x,1._dp)
        if(h>0) then
          call stripe(x,(2*p*x-t)/h); call stripe((1+2*p*x)/h,x)
        end if
      end do
      det=h*h-4*p*p
      if(det>1.e-15_dp) call stripe((h-2*p*t)/det,(2*p-h*t)/det)
    else
      do j=0,ng-1
        do i=0,ng-1
          grid(i,j)=height(a,b,period*[i,j]/ng)
        end do
      end do
      do j=0,ng-1
        do i=0,ng-1
          seed=.true.
          do u=-1,1
            do v=-1,1
              r=modulo(i+u,ng); s=modulo(j+v,ng)
              if(grid(r,s)>grid(i,j).or.(grid(r,s)==grid(i,j).and.r+ng*s<i+ng*j)) seed=.false.
            end do
          end do
          if(seed) call insert(peaks,np,ascend(a,b,period*[i,j]/ng))
        end do
      end do
    end if
    nc=np
    if(np==0) return
    i=maxloc(peaks(:np)%height,dim=1)
    tmp=peaks(1); peaks(1)=peaks(i); peaks(i)=tmp
    do j=1,np
      tmp=peak(wrap(-peaks(j)%k),peaks(j)%height)
      call insert(peaks,nc,tmp)
    end do
  contains
    subroutine stripe(ux,uy)
      real(dp),intent(in) :: ux,uy
      real(dp) :: k(2),x0,y0,grad(2),xx,xy,yy,val
      integer :: r1,s1
      if(max(abs(ux),abs(uy))>1+1.e-13_dp) return
      x0=asin(min(1._dp,max(-1._dp,ux))); y0=acos(min(1._dp,max(-1._dp,uy)))
      do r1=1,2
        do s1=1,-1,-2
          k=wrap([merge(x0,pi-x0,r1==1),s1*y0])
          call derivatives(a,b,k,val,grad,xx,xy,yy)
          if(max(xx,yy)<=1.e-11_dp.and.xx*yy-xy*xy>=-1.e-11_dp) call insert(peaks,np,peak(k,val))
        end do
      end do
    end subroutine
  end subroutine

  ! Intersect a translated Brillouin zone with all nearby bisecting half-planes.
  subroutine cell(peaks,id,poly,n)
    type(peak),intent(in) :: peaks(:)
    integer,intent(in) :: id
    real(dp),intent(out) :: poly(2,max_vertices)
    integer,intent(out) :: n
    real(dp) :: base(2),normal(2),mid,prev(2),fp,fn,tmp(2,max_vertices)
    integer :: i,j,u,v,m
    poly(:,:4)=reshape([-pi,-pi,pi,-pi,pi,pi,-pi,pi],[2,4]); n=4
    do i=1,size(peaks)
      if(i==id) cycle
      base=wrap(peaks(i)%k-peaks(id)%k)
      do v=-1,1
        do u=-1,1
          normal=base+period*[u,v]; mid=dot_product(normal,normal)/2
          prev=poly(:,n); fp=dot_product(prev,normal)-mid; m=0
          do j=1,n
            fn=dot_product(poly(:,j),normal)-mid
            if(m>max_vertices-2) error stop 'Unexpected cell complexity'
            if((fn<0).neqv.(fp<0)) then
              m=m+1; tmp(:,m)=prev+(poly(:,j)-prev)*(fp/(fp-fn))
            end if
            if(fn<=0) then
              m=m+1; tmp(:,m)=poly(:,j)
            end if
            prev=poly(:,j); fp=fn
          end do
          n=m
          if(n==0) return
          poly(:,:n)=tmp(:,:n)
        end do
      end do
    end do
  end subroutine
end module
