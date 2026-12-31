module bvmc_batched_exchange_mod
  ! Exact full-H (or identical selected-bond) aggregation. Failure requests
  ! the legacy per-exchange route; sampling amplitudes/weights stay external.
  ! All orders use the guarded real64 batch, then explicit finite exchanges.
  ! used_quad is retained as a legacy interface and is always false.
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use bvmc_precision, only : dp,i8
  use bvmc_model_mod, only : square_model_t
  implicit none
  private
  integer, parameter :: MAX_ORDER=22, REBASE_INTERVAL=8
  real(dp), parameter :: RELATIVE_TARGET=1.0e-8_dp
  real(dp), parameter :: CLIP_ABSOLUTE_BUDGET=1.0e-12_dp
  real(dp), parameter :: ROUNDING_ALLOWANCE=4096.0_dp
  real(dp), parameter :: COLUMN_ALLOWANCE=64.0_dp
  public :: batched_weighted_local_energy, batched_exchange_selftest
contains
  subroutine batched_weighted_local_energy(model,pair,spin,logamp,phase,base_logamp, &
                         global_logweight_shift,bond_id,weighted_energy,max_condition,ok,used_quad)
    type(square_model_t), intent(in) :: model
    real(dp), intent(in) :: pair(:,:),logamp,phase,base_logamp,global_logweight_shift
    integer, intent(in) :: spin(:),bond_id(:)
    real(dp), intent(out) :: weighted_energy,max_condition
    logical, intent(out) :: ok,used_quad
    integer :: n,m,i,j,a,b,k,iu,id
    integer :: up(MAX_ORDER),dn(MAX_ORDER),up_position(2*MAX_ORDER),dn_position(2*MAX_ORDER)
    real(dp) :: aa(MAX_ORDER,MAX_ORDER),cc(MAX_ORDER,MAX_ORDER),rr(MAX_ORDER,MAX_ORDER)
    real(dp) :: jj(MAX_ORDER,MAX_ORDER),jabs(MAX_ORDER,MAX_ORDER)
    real(dp) :: pair_scale,log_pair_scale,diag,draw_scale,sum_abs_j,log_factorial
    real(dp) :: log_num,phase_num,condition,logweight,weighted_upper,logoff,weight,off,logclip
    logical :: numerator_ok
    weighted_energy=0.0_dp;max_condition=1.0_dp;ok=.false.;used_quad=.false.
    m=model%nsite
    if(m<2 .or. mod(m,2)/=0 .or. m>2*MAX_ORDER) return
    n=m/2
    if(size(pair,1)/=m .or. size(pair,2)/=m .or. size(spin)/=m) return
    if(size(bond_id)==0 .or. model%nbonds<1 .or. size(bond_id)>4096) return
    if(.not.allocated(model%bond_i)) return
    if(.not.allocated(model%bond_j)) return
    if(.not.allocated(model%bond_jex)) return
    if(size(model%bond_i)<model%nbonds .or. size(model%bond_j)<model%nbonds .or. &
       size(model%bond_jex)<model%nbonds) return
    if(any(abs(spin)/=1) .or. count(spin==1)/=n) return
    if(abs(phase)/=1.0_dp) return
    if(.not.ieee_is_finite(logamp) .or. .not.ieee_is_finite(base_logamp) .or. &
       .not.ieee_is_finite(global_logweight_shift)) return
    if(.not.all(ieee_is_finite(pair))) return
    if(.not.all(ieee_is_finite(model%bond_jex(1:model%nbonds)))) return
    ! The algebra requires an exactly antisymmetric stored input. No tiny
    ! entries are removed and no approximate antisymmetrization is applied.
    do j=1,m
      do i=1,m
        if(pair(i,j)/=-pair(j,i)) return
      end do
    end do
    pair_scale=maxval(abs(pair));if(pair_scale<=0.0_dp) return
    log_pair_scale=log(pair_scale)
    up_position=0;dn_position=0;iu=0;id=0
    do i=1,m
      if(spin(i)==1) then
        iu=iu+1;up(iu)=i;up_position(i)=iu
      else
        id=id+1;dn(id)=i;dn_position(i)=id
      end if
    end do
    jj=0.0_dp;jabs=0.0_dp;diag=0.0_dp;sum_abs_j=0.0_dp
    do b=1,model%nbonds
      i=model%bond_i(b);j=model%bond_j(b)
      if(i<1.or.i>m.or.j<1.or.j>m) return
      diag=diag+0.25_dp*model%bond_jex(b)*real(spin(i)*spin(j),dp)
    end do
    do k=1,size(bond_id)
      b=bond_id(k);if(b<1.or.b>model%nbonds) return
      i=model%bond_i(b);j=model%bond_j(b)
      if(spin(i)==spin(j)) cycle
      if(spin(i)==1) then
        a=up_position(i);id=dn_position(j)
      else
        a=up_position(j);id=dn_position(i)
      end if
      jj(a,id)=jj(a,id)+model%bond_jex(b)
      jabs(a,id)=jabs(a,id)+abs(model%bond_jex(b))
      sum_abs_j=sum_abs_j+abs(model%bond_jex(b))
    end do
    if(.not.all(ieee_is_finite(jj)) .or. .not.all(ieee_is_finite(jabs))) return
    if(.not.ieee_is_finite(diag) .or. .not.ieee_is_finite(sum_abs_j)) return
    ! Even a structurally zero F takes the legacy route, preserving all
    ! per-bond exact-node and clipping semantics and counters.
    if(.not.any(jj(1:n,1:n)/=0.0_dp)) return
    draw_scale=real(model%nbonds,dp)/real(size(bond_id),dp)
    logweight=2.0_dp*(logamp-base_logamp)-global_logweight_shift
    if(.not.ieee_is_finite(logweight)) return
    if(logweight>log(huge(1.0_dp))-4.0_dp) return
    ! n!*max|p|**n bounds every exchanged permanent. Reject ranges where
    ! legacy's individual +700 clipping could alter the aggregate estimator.
    log_factorial=0.0_dp
    do i=2,n
      log_factorial=log_factorial+log(real(i,dp))
    end do
    weighted_upper=logamp+real(n,dp)*log_pair_scale+log_factorial- &
                   2.0_dp*base_logamp-global_logweight_shift
    if(.not.ieee_is_finite(weighted_upper) .or. weighted_upper>698.0_dp) return
    ! Legacy floors nonzero per-bond exponentials at -700. The total
    ! absolute contribution of that floor is bounded before aggregation.
    logclip=log(0.5_dp*draw_scale/real(m,dp))+log(sum_abs_j)-700.0_dp
    if(logclip>log(CLIP_ABSOLUTE_BUDGET)) return
    do b=1,n
      do a=1,n
        aa(a,b)=pair(up(a),dn(b))/pair_scale
        cc(a,b)=pair(up(a),up(b))/pair_scale
        rr(a,b)=pair(dn(a),dn(b))/pair_scale
      end do
    end do
    call accumulate_dp(aa(1:n,1:n),cc(1:n,1:n),rr(1:n,1:n),jj(1:n,1:n), &
                       jabs(1:n,1:n),4*size(bond_id)+8*n+256,log_num,phase_num,condition,numerator_ok)
    max_condition=max(1.0_dp,condition)
    ! An unsuccessful aggregate requests the existing explicit-exchange
    ! energy path. There is no high-precision retry in this build.
    ! An exact or uncertain zero F is not assigned a floating sign. The
    ! unchanged per-bond routine resolves it with its existing certificates.
    if(.not.numerator_ok) return
    log_num=log_num+real(n,dp)*log_pair_scale
    logoff=logamp+log_num-2.0_dp*base_logamp-global_logweight_shift
    if(.not.ieee_is_finite(logoff)) return
    if(logoff>log(huge(1.0_dp))-4.0_dp) return
    weight=exp(max(-700.0_dp,logweight))
    off=0.5_dp*draw_scale*(phase*phase_num)*exp(logoff)
    weighted_energy=(weight*diag+off)/real(m,dp)
    ok=ieee_is_finite(weighted_energy)
    if(.not.ok) weighted_energy=0.0_dp
  end subroutine batched_weighted_local_energy
  pure subroutine accumulate_dp(a,cross_same,down_same,jcoupling,jabsolute,coefficient_steps, &
                             log_num,phase_num,condition,ok)
    real(dp), intent(in) :: a(:,:),cross_same(:,:),down_same(:,:),jcoupling(:,:),jabsolute(:,:)
    integer, intent(in) :: coefficient_steps
    real(dp), intent(out) :: log_num,phase_num,condition
    logical, intent(out) :: ok
    integer :: n,i,b,j,row,bit
    integer(i8) :: step,nterm,gray,newgray,diff
    real(dp) :: ja(size(a,1),size(a,1)),col(size(a,1)),v(size(a,1)),q(size(a,1)),f(size(a,1))
    real(dp) :: ds(size(a,1)),pre(0:size(a,1)),suf(1:size(a,1)+1)
    real(dp) :: qbound(size(a,1)),fbound(size(a,1)),cbound(size(a,1)),colerror(size(a,1))
    real(dp) :: upperpre(0:size(a,1)),uppersuf(1:size(a,1)+1)
    real(dp) :: midupper,prod1upper,prod2upper,error_bound,error_term,coefferror
    real(dp) :: term,total,correction,y,t,delta,old,mid,prod1,prod2,bound,boundterm,kappa,limit
    n=size(a,1);log_num=-huge(1.0_dp);phase_num=0.0_dp;condition=huge(1.0_dp);ok=.false.
    ja=jcoupling*a;ds=1.0_dp
    col=sum(a,dim=1);v=sum(cross_same,dim=1);q=sum(ja,dim=1)
    qbound=sum(jabsolute*abs(a),dim=1);cbound=sum(abs(cross_same),dim=1)
    ! For n<=22 and eight sign updates between direct reconstructions,
    ! 64 ulps times each absolute column sum conservatively covers the
    ! normalized input, reconstruction, and Gray-update rounding.
    colerror=real(COLUMN_ALLOWANCE,dp)*epsilon(1.0_dp)*sum(abs(a),dim=1)
    coefferror=real(coefficient_steps,dp)*epsilon(1.0_dp)
    do b=1,n
      fbound(b)=sum(jabsolute(:,b)*cbound)
    end do
    total=0.0_dp;correction=0.0_dp;bound=0.0_dp;error_bound=0.0_dp
    delta=1.0_dp;gray=0_i8;nterm=shiftl(1_i8,n-1)
    do step=0_i8,nterm-1_i8
      pre(0)=1.0_dp;upperpre(0)=1.0_dp
      do b=1,n
        pre(b)=pre(b-1)*col(b)
        upperpre(b)=upperpre(b-1)*(abs(col(b))+colerror(b))
      end do
      suf(n+1)=1.0_dp;uppersuf(n+1)=1.0_dp
      do b=n,1,-1
        suf(b)=suf(b+1)*col(b)
        uppersuf(b)=uppersuf(b+1)*(abs(col(b))+colerror(b))
      end do
      do b=1,n
        f(b)=0.0_dp
        do i=1,n
          f(b)=f(b)+jcoupling(i,b)*ds(i)*v(i)
        end do
      end do
      term=0.0_dp;boundterm=0.0_dp;error_term=0.0_dp
      do b=1,n
        prod1=pre(b-1)*suf(b+1)
        prod1upper=upperpre(b-1)*uppersuf(b+1)
        term=term-q(b)*prod1
        boundterm=boundterm+qbound(b)*abs(prod1)
        error_term=error_term+qbound(b)*(max(0.0_dp,prod1upper-abs(prod1))+coefferror*prod1upper)
        mid=pre(b-1);midupper=upperpre(b-1)
        do j=b+1,n
          prod2=mid*suf(j+1)
          prod2upper=midupper*uppersuf(j+1)
          term=term+down_same(b,j)*(f(b)-f(j))*prod2
          ! Positive primitive bounds include cancellation inside q/v/f.
          boundterm=boundterm+abs(down_same(b,j))*(fbound(b)+fbound(j))*abs(prod2)
          ! Product perturbations also protect near-zero signed columns.
          ! coefficient_steps covers original drawn-coupling additions and
          ! the primitive contractions/products/final compensated sum.
          error_term=error_term+abs(down_same(b,j))*(fbound(b)+fbound(j))* &
                (max(0.0_dp,prod2upper-abs(prod2))+coefferror*prod2upper)
          mid=mid*col(j);midupper=midupper*(abs(col(j))+colerror(j))
        end do
      end do
      term=delta*term;y=term-correction;t=total+y
      correction=(t-total)-y;total=t;bound=bound+boundterm;error_bound=error_bound+error_term
      if(step==nterm-1_i8) exit
      newgray=ieor(step+1_i8,shiftr(step+1_i8,1));diff=ieor(gray,newgray)
      bit=trailz(diff);row=bit+2;old=ds(row);ds(row)=-old
      if(mod(step+1_i8,int(REBASE_INTERVAL,i8))==0_i8) then
        do b=1,n
          col(b)=sum(a(:,b)*ds);v(b)=sum(cross_same(:,b)*ds);q(b)=sum(ja(:,b)*ds)
        end do
      else
        do b=1,n
          col(b)=col(b)-2.0_dp*old*a(row,b)
          v(b)=v(b)-2.0_dp*old*cross_same(row,b)
          q(b)=q(b)-2.0_dp*old*ja(row,b)
        end do
      end if
      delta=-delta;gray=newgray
    end do
    if(.not.ieee_is_finite(total) .or. .not.ieee_is_finite(bound) .or. &
       .not.ieee_is_finite(error_bound)) return
    if(abs(total)<=100.0_dp*tiny(1.0_dp)*max(1.0_dp,bound)) return
    kappa=max(1.0_dp,bound/abs(total))
    if(kappa<=real(huge(1.0_dp),dp))condition=real(kappa,dp)
    ! These numerical guards are deliberately conservative but are not a
    ! symbolic exact-zero proof. Zero/nonfinite/severe sums use legacy.
    limit=real(RELATIVE_TARGET,dp)/(real(ROUNDING_ALLOWANCE,dp)*epsilon(1.0_dp))
    if(kappa>limit) return
    if(error_bound/abs(total)>real(RELATIVE_TARGET,dp)) return
    log_num=real(log(abs(total))-real(n-1,dp)*log(2.0_dp),dp)
    phase_num=real(sign(1.0_dp,total),dp)
    ok=ieee_is_finite(log_num)
  end subroutine accumulate_dp

  pure subroutine batched_exchange_selftest(passed)
    logical, intent(out) :: passed
    real(dp) :: a(2,2),c(2,2),r(2,2),j(2,2),ja(2,2),logn,phase,cond,expected,sw(2,2),actual
    integer :: aa,bb,i,k
    logical :: ok
    a(1,:)=[1.0_dp,2.0_dp];a(2,:)=[3.0_dp,-1.0_dp]
    c=0.0_dp;c(1,2)=4.0_dp;c(2,1)=-4.0_dp
    r=0.0_dp;r(1,2)=5.0_dp;r(2,1)=-5.0_dp
    j(1,:)=[-2.0_dp,0.0_dp];j(2,:)=[1.0_dp,3.0_dp];ja=abs(j)
    expected=0.0_dp
    do bb=1,2
      do aa=1,2
        sw=a;sw(:,bb)=c(:,aa);sw(aa,:)=r(bb,:);sw(aa,bb)=-a(aa,bb)
        expected=expected+j(aa,bb)*(sw(1,1)*sw(2,2)+sw(1,2)*sw(2,1))
      end do
    end do
    call accumulate_dp(a,c,r,j,ja,300,logn,phase,cond,ok)
    passed=ok
    if(.not.ok) return
    actual=phase*exp(logn)
    passed=abs(actual-expected)<=1.0e-12_dp*max(1.0_dp,abs(expected))
  end subroutine batched_exchange_selftest
end module bvmc_batched_exchange_mod
