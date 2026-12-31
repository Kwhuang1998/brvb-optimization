! Thermodynamic Wick energy with explicit separation of the condensate.
module continuum_wick
  use square_base, only: dp,pi,nb,nv,build_ansatz,ieee_is_finite
  use soft_points
  implicit none
  private
  public :: continuum_energy
  type :: node
    real(dp) :: sn(nb),cs(nb),weight,d,base
  end type
  type :: polygon
    real(dp) :: corner(2,max_vertices)
    integer :: n
  end type
contains
  subroutine gauss(n,x,w)
    integer,intent(in) :: n
    real(dp),intent(out) :: x(n),w(n)
    integer :: i,k,it
    real(dp) :: t,p,q,r,slope,step
    do i=1,(n+1)/2
      t=cos(pi*(i-.25_dp)/(n+.5_dp))
      do it=1,80
        p=1; q=0
        do k=1,n
          r=q; q=p; p=((2*k-1)*t*q-(k-1)*r)/k
        end do
        slope=n*(q-t*p)/(1-t*t)
        step=p/slope; t=t-step
        if(abs(step)<2.e-16_dp) exit
      end do
      x(i)=(1-t)/2; x(n+1-i)=(1+t)/2
      w(i)=1/((1-t*t)*slope*slope); w(n+1-i)=w(i)
    end do
  end subroutine

  subroutine continuum_energy(fam,theta,j2,j3,n,out,info)
    integer,intent(in) :: fam,n
    real(dp),intent(in) :: theta(6),j2,j3
    real(dp),intent(out) :: out(11)
    integer,intent(out) :: info
    type(peak) :: peak_list(max_peaks)
    type(polygon) :: zone(max_peaks)
    type(node),allocatable :: nodes(:)
    real(dp) :: a(nb),b(nb),da(nb,nv),db(nb,nv),x(n),w(n),k(2),u(2),v(2),ray(2),jac,area,edge
    real(dp) :: dn,cap,n0,eta,lo,hi,res,trial,num,gap,ad,h,omega,val,soft_w,d,weight
    real(dp) :: aa(nb),bb(nb),soft_a(nb),soft_b(nb),sn(nb),cs(nb),jj(nb),e
    integer :: np,nc,i,j,t,r,s,nn,ns,nvtx
    out=0; info=1
    if(fam<1.or.fam>4.or.n<4.or.n>512) return
    call build_ansatz(fam,[theta,0._dp],a,b,da,db)
    call locate(fam,a,b,peak_list,np,nc)
    if(np==0) return
    edge=peak_list(1)%height
    call gauss(n,x,w)
    info=2; nvtx=0
    do i=1,nc
      call cell(peak_list(:nc),i,zone(i)%corner,zone(i)%n)
      if(zone(i)%n<3) return
      nvtx=nvtx+zone(i)%n
    end do
    allocate(nodes(nvtx*n*n)); nn=0; area=0
    ! Radial integration from the soft point cancels the integrable 1/k singularity.
    info=3
    do i=1,nc
      do j=1,zone(i)%n
        u=zone(i)%corner(:,j); v=zone(i)%corner(:,1+mod(j,zone(i)%n))
        jac=abs(u(1)*v(2)-u(2)*v(1))/(period*period)
        if(jac<1.e-17_dp) cycle
        do s=1,n
          ray=u+(v-u)*x(s)
          do r=1,n
            k=peak_list(i)%k+ray*x(r); nn=nn+1
            associate(pt=>nodes(nn))
              call harmonics(k,pt%sn,pt%cs)
              pt%weight=jac*w(s)*w(r)*x(r)
              pt%d=2*dot_product(a,pt%sn)
              pt%base=edge+2*dot_product(b,pt%cs)-abs(pt%d)
              if(pt%base< -2.e-10_dp*(1+abs(edge))) return
              pt%base=max(pt%base,1.e-20_dp)
              area=area+pt%weight
            end associate
          end do
        end do
      end do
    end do
    info=4
    if(abs(area-1)>1.e-9_dp) return
    cap=density(0._dp,dn); eta=0; n0=max(0._dp,1-cap)
    if(cap>1) then
      lo=0; hi=2*abs(edge)+1
      do while(density(hi,dn)>1)
        hi=hi*2
      end do
      eta=min(.01_dp,.5_dp*hi)
      do i=1,85
        res=density(eta,dn)-1
        if(abs(res)<5.e-13_dp) exit
        if(res>0) then
          lo=eta
        else
          hi=eta
        end if
        trial=eta-res/dn
        if(trial<=lo.or.trial>=hi) trial=(lo+hi)/2
        eta=trial
      end do
    end if
    aa=0; bb=0; num=0; gap=huge(1._dp)
    do t=1,nn
      associate(pt=>nodes(t))
        ad=abs(pt%d); h=pt%base+eta; omega=sqrt(h*(2*ad+h))
        val=pt%d**2/(omega*(ad+h+omega))
        num=num+pt%weight*val; gap=min(gap,omega)
        aa=aa+pt%weight*.5_dp*pt%sn*pt%d/omega
        bb=bb+pt%weight*.5_dp*pt%cs*val
      end associate
    end do
    soft_a=0; soft_b=0; soft_w=0; ns=0
    do i=1,np
      if(edge-peak_list(i)%height>=2.e-11_dp*(1+abs(edge))) cycle
      call harmonics(peak_list(i)%k,sn,cs)
      d=2*dot_product(a,sn); weight=sqrt(abs(d))
      ns=ns+1; soft_w=soft_w+weight
      soft_a=soft_a+sign(weight,d)*sn; soft_b=soft_b+weight*cs
      gap=min(gap,sqrt(eta*(2*abs(d)+eta)))
    end do
    info=5
    if(soft_w<1.e-15_dp.or.abs(num+n0-1)>1.e-9_dp) return
    aa=aa+.5_dp*n0*soft_a/soft_w; bb=bb+.5_dp*n0*soft_b/soft_w
    jj=[1._dp,1._dp,j2,j2,j3,j3]
    e=1.5_dp*sum(jj*(bb*bb-aa*aa))
    out=[e,n0,num+n0-1,eta,edge,peak_list(1)%k/pi,cap,area-1,gap,real(ns,dp)]
    info=merge(0,6,all(ieee_is_finite(out)))
  contains
    real(dp) function density(offset,deriv)
      real(dp),intent(in) :: offset
      real(dp),intent(out) :: deriv
      real(dp) :: delta,h0,w0
      integer :: l
      density=0; deriv=0
      do l=1,nn
        associate(pt=>nodes(l))
          delta=abs(pt%d); h0=pt%base+offset; w0=sqrt(h0*(2*delta+h0))
          density=density+pt%weight*delta**2/(w0*(delta+h0+w0))
          deriv=deriv-pt%weight*delta**2/w0**3
        end associate
      end do
    end function
  end subroutine
end module
