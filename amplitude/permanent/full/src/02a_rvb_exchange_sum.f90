module rvb_exchange_sum
  ! Exact Hamiltonian exchange numerator, sharing one Gray-code walk across
  ! all bonds and J1/J2/J3 components. No division by Psi or a column sum.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use bvmc_precision, only: dp,i8
  use bvmc_model_mod, only: square_model_t
  implicit none
  private
  public :: exchange_hamiltonian_sums, exchange_sum_kernel, reset_exchange_counters
  integer(i8), public :: batch_calls=0, batch_components=0, fallback_components=0
  integer, parameter :: rebase_interval=8
  real(dp), parameter :: relative_target=1.e-9_dp
contains
  subroutine reset_exchange_counters()
    batch_calls=0;batch_components=0;fallback_components=0
  end subroutine

  subroutine exchange_hamiltonian_sums(model,a,spin,sw,logscale,reliable,check_roundoff)
    type(square_model_t),intent(in)::model
    real(dp),intent(in)::a(:,:)
    integer,intent(in)::spin(:)
    real(dp),intent(out)::sw(3),logscale
    logical,intent(out)::reliable(3)
    logical,optional,intent(in)::check_roundoff
    integer::n,nu,nd,i,j,b,c,r,s,k,nc
    integer::up(size(spin)/2),dn(size(spin)/2),pos(size(spin)),components(3)
    real(dp)::scale_a,mat(size(spin)/2,size(spin)/2),uu(size(spin)/2,size(spin)/2)
    real(dp)::dd(size(spin)/2,size(spin)/2),coupling(size(spin)/2,size(spin)/2,3)
    real(dp)::packed(size(spin)/2,size(spin)/2,3),ans(3),err(3)
    logical::good(3),has_same,estimate_error
    estimate_error=.true.;if(present(check_roundoff))estimate_error=check_roundoff
    sw=0;logscale=0;reliable=.false.
    n=size(spin)/2
    if(n<1.or.n>18.or.size(spin)/=2*n.or.sum(spin)/=0.or.any(abs(spin)/=1))return
    if(size(a,1)/=2*n.or.size(a,2)/=2*n.or.model%nsite/=2*n)return
    if(.not.all(ieee_is_finite(a)).or.any(a/=-transpose(a)))return
    ! Only the guarded compatibility mode keeps the old exact-AB shortcut.
    ! Batch-only mode evaluates the same polynomial for either support.
    if(estimate_error.and.n>=8.and.allocated(model%x).and.allocated(model%y))then
      has_same=.false.
      do j=1,2*n
        do i=1,j-1
          if(modulo(model%x(i)+model%y(i)-model%x(j)-model%y(j),2)==0.and.a(i,j)/=0)has_same=.true.
        end do
      end do
      if(.not.has_same)return
    end if
    scale_a=maxval(abs(a));if(scale_a==0)return
    nu=0;nd=0
    do i=1,2*n
      if(spin(i)==1)then
        nu=nu+1;up(nu)=i;pos(i)=nu
      else
        nd=nd+1;dn(nd)=i;pos(i)=nd
      end if
    end do
    mat=a(up,dn)/scale_a;uu=a(up,up)/scale_a;dd=a(dn,dn)/scale_a
    coupling=0
    do b=1,model%nbonds
      if(model%bond_jex(b)==0)cycle
      i=model%bond_i(b);j=model%bond_j(b);c=1+(model%bond_kind(b)-1)/2
      if(c<1.or.c>3)return
      if(i==j.or.spin(i)==spin(j))cycle
      if(spin(i)==1)then
        r=pos(i);s=pos(j)
      else
        r=pos(j);s=pos(i)
      end if
      ! Duplicate finite-torus bonds retain their original multiplicity.
      coupling(r,s,c)=coupling(r,s,c)+model%bond_jex(b)
    end do
    nc=0
    do c=1,3
      if(any(coupling(:,:,c)/=0))then
        nc=nc+1;components(nc)=c;packed(:,:,nc)=coupling(:,:,c)
      else
        reliable(c)=.true.
      end if
    end do
    if(nc==0)return
    batch_calls=batch_calls+1
    call exchange_sum_kernel(mat,uu,dd,packed(:,:,:nc),ans(:nc),err(:nc),good(:nc),estimate_error)
    logscale=real(n,dp)*log(scale_a)
    do k=1,nc
      c=components(k);sw(c)=ans(k);reliable(c)=good(k)
      if(good(k))then
        batch_components=batch_components+1
      else
        fallback_components=fallback_components+1
      end if
    end do
  end subroutine

  subroutine exchange_sum_kernel(m,u,d,jc,sw,roundoff_estimate,reliable,check_roundoff)
    ! sw(c)=sum_{r,s} jc(r,s,c) perm(M after exchanging up_r/down_s).
    ! u(r,k)=a(up_r,up_k), d(s,t)=a(down_s,down_t).
    ! The returned raw polynomial can be nonzero even when perm(M)=0.
    real(dp),intent(in)::m(:,:),u(:,:),d(:,:),jc(:,:,:)
    real(dp),intent(out)::sw(:),roundoff_estimate(:)
    logical,intent(out)::reliable(:)
    logical,optional,intent(in)::check_roundoff
    integer::n,nc,b,t,r,c,row,k
    integer::nr(size(m,1),size(jc,3)),rows(size(m,1),size(m,1),size(jc,3))
    real(dp)::jvals(size(m,1),size(m,1),size(jc,3))
    integer(i8)::step,terms,gray,nextgray
    real(dp)::signs(size(m,1)),col(size(m,1)),v(size(m,1)),q(size(m,1),size(jc,3))
    real(dp)::f(size(m,1),size(jc,3)),jm(size(m,1),size(m,1),size(jc,3))
    real(dp)::qb(size(m,1),size(jc,3)),vb(size(m,1)),fb(size(m,1),size(jc,3))
    real(dp)::ce(size(m,1)),pre(0:size(m,1)),suf(size(m,1)+1)
    real(dp)::preup(0:size(m,1)),sufup(size(m,1)+1)
    real(dp)::total(size(jc,3)),comp(size(jc,3)),term(size(jc,3)),et(size(jc,3))
    real(dp)::mid,midup,prod1,prod2,pup1,pup2,w,old,y,z,coefeps,factor
    logical::second,estimate_error
    estimate_error=.true.;if(present(check_roundoff))estimate_error=check_roundoff
    n=size(m,1);nc=size(jc,3);sw=0;roundoff_estimate=0;reliable=.false.
    if(n<1.or.n>18.or.size(m,2)/=n)return
    if(size(u,1)/=n.or.size(u,2)/=n.or.size(d,1)/=n.or.size(d,2)/=n)return
    if(size(jc,1)/=n.or.size(jc,2)/=n.or.size(sw)/=nc)return
    if(.not.all(ieee_is_finite(m)).or..not.all(ieee_is_finite(u)).or. &
       .not.all(ieee_is_finite(d)).or..not.all(ieee_is_finite(jc)))return
    if(any(u/=-transpose(u)).or.any(d/=-transpose(d)))return
    signs=1;col=sum(m,dim=1);v=sum(u,dim=1)
    if(estimate_error)then
      vb=sum(abs(u),dim=1);ce=64*epsilon(1._dp)*sum(abs(m),dim=1)
      coefeps=real(8*n*n+256,dp)*epsilon(1._dp)
    end if
    do c=1,nc
      jm(:,:,c)=jc(:,:,c)*m;q(:,c)=sum(jm(:,:,c),dim=1)
      if(estimate_error)qb(:,c)=sum(abs(jm(:,:,c)),dim=1)
      do b=1,n
        if(estimate_error)fb(b,c)=sum(abs(jc(:,b,c))*vb)
        nr(b,c)=0
        do r=1,n
          if(jc(r,b,c)==0)cycle
          nr(b,c)=nr(b,c)+1;rows(nr(b,c),b,c)=r;jvals(nr(b,c),b,c)=jc(r,b,c)
        end do
      end do
    end do
    second=any(u/=0).and.any(d/=0)
    total=0;comp=0;gray=0;w=1;terms=shiftl(1_i8,n-1)
    do step=0,terms-1
      pre(0)=1;preup(0)=1
      do b=1,n
        pre(b)=pre(b-1)*col(b)
        if(estimate_error)preup(b)=preup(b-1)*(abs(col(b))+ce(b))
      end do
      suf(n+1)=1;sufup(n+1)=1
      do b=n,1,-1
        suf(b)=suf(b+1)*col(b)
        if(estimate_error)sufup(b)=sufup(b+1)*(abs(col(b))+ce(b))
      end do
      if(second)then
        do c=1,nc
          do b=1,n
            f(b,c)=0
            do k=1,nr(b,c)
              r=rows(k,b,c);f(b,c)=f(b,c)+jvals(k,b,c)*signs(r)*v(r)
            end do
          end do
        end do
      end if
      term=0;et=0
      do b=1,n
        prod1=pre(b-1)*suf(b+1)
        if(estimate_error)pup1=preup(b-1)*sufup(b+1)
        do c=1,nc
          term(c)=term(c)-q(b,c)*prod1
          if(estimate_error)et(c)=et(c)+qb(b,c)*(max(0._dp,pup1-abs(prod1))+coefeps*pup1)
        end do
        if(.not.second)cycle
        mid=pre(b-1)
        if(estimate_error)midup=preup(b-1)
        do t=b+1,n
          prod2=mid*suf(t+1)
          if(estimate_error)pup2=midup*sufup(t+1)
          do c=1,nc
            term(c)=term(c)+d(b,t)*(f(b,c)-f(t,c))*prod2
            if(estimate_error)et(c)=et(c)+abs(d(b,t))*(fb(b,c)+fb(t,c))* &
                 (max(0._dp,pup2-abs(prod2))+coefeps*pup2)
          end do
          mid=mid*col(t)
          if(estimate_error)midup=midup*(abs(col(t))+ce(t))
        end do
      end do
      do c=1,nc
        y=w*term(c)-comp(c);z=total(c)+y;comp(c)=(z-total(c))-y;total(c)=z
        if(estimate_error)roundoff_estimate(c)=roundoff_estimate(c)+et(c)
      end do
      if(step==terms-1)exit
      nextgray=ieor(step+1,shiftr(step+1,1));row=trailz(ieor(gray,nextgray))+2
      old=signs(row);signs(row)=-old
      if(mod(step+1,int(rebase_interval,i8))==0)then
        do b=1,n
          col(b)=sum(m(:,b)*signs);v(b)=sum(u(:,b)*signs)
          do c=1,nc
            q(b,c)=sum(jm(:,b,c)*signs)
          end do
        end do
      else
        col=col-2*old*m(row,:);v=v-2*old*u(row,:)
        do c=1,nc
          q(:,c)=q(:,c)-2*old*jm(row,:,c)
        end do
      end if
      gray=nextgray;w=-w
    end do
    factor=2._dp**(1-n)
    sw=total*factor
    if(.not.estimate_error)then
      ! No fallback policy: retain every finite polynomial result, including
      ! zero exchange sums. -1 means the error estimate was not evaluated.
      roundoff_estimate=-1._dp;reliable=ieee_is_finite(sw);return
    end if
    roundoff_estimate=roundoff_estimate*factor
    do c=1,nc
      if(.not.ieee_is_finite(sw(c)).or..not.ieee_is_finite(roundoff_estimate(c)))cycle
      ! A numerical zero with cancellation goes through the original exact
      ! finite-swap route; no configuration or nonzero contribution is dropped.
      if(abs(sw(c))<=100*tiny(1._dp))cycle
      reliable(c)=roundoff_estimate(c)<=relative_target*abs(sw(c))
    end do
  end subroutine
end module rvb_exchange_sum
