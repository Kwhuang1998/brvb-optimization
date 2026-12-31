module rvb_amplitude
  ! Direct, real, antisymmetric amplitude-product RVB.  There is deliberately
  ! no mean-field Hamiltonian or spatial-symmetry restriction in this module.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use bvmc_precision, only: dp, i8
  use bvmc_permanent_mod, only: permanent_logphase
  implicit none
  private
  public :: make_indices, unpack_amplitudes, pack_amplitudes
  public :: evaluate_amplitude, permanent_with_gradient
  public :: evaluate_scaled_amplitude
  public :: complex_optimization_supported, evaluate_complex_amplitude
  public :: reset_kernel_counters
  logical, public :: block_factorization=.true.
  integer(i8), public :: block_gradient_calls=0_i8,block_gradient_fallbacks=0_i8
  integer, parameter, public :: max_permanent_order=18
  logical, parameter :: complex_optimization_supported=.false.
  real(dp), parameter, public :: kernel_precision_target=1.0e-9_dp
  integer(i8), public :: gradient_calls=0_i8, amplitude_calls=0_i8
  integer(i8), public :: gradient_quad_calls=0_i8, gradient_failures=0_i8
  integer(i8), public :: certified_node_calls=0_i8, independent_checks=0_i8
  integer(i8), public :: gradient_crosscheck_disagreements=0_i8
  ! Retained scratch buffers avoid allocating O(2**n) memory every sample.
  ! Each MPI process owns these buffers; calls from OpenMP threads need an
  ! external critical section (the current production sampler is MPI only).
  real(dp), allocatable, save :: f(:),fa(:),adj(:),adja(:),adj_comp(:)
contains
  subroutine reset_kernel_counters()
    block_gradient_calls=0_i8;block_gradient_fallbacks=0_i8
    gradient_calls=0_i8;amplitude_calls=0_i8
    gradient_quad_calls=0_i8;gradient_failures=0_i8
    certified_node_calls=0_i8;independent_checks=0_i8;gradient_crosscheck_disagreements=0_i8
  end subroutine

  subroutine make_indices(n,pi,pj)
    integer,intent(in)::n
    integer,allocatable,intent(out)::pi(:),pj(:)
    integer::i,j,k
    if(n<0)error stop 'make_indices: negative site count'
    allocate(pi(n*(n-1)/2),pj(n*(n-1)/2));k=0
    do i=1,n-1
      do j=i+1,n
        k=k+1;pi(k)=i;pj(k)=j
      end do
    end do
  end subroutine

  subroutine unpack_amplitudes(n,theta,a)
    integer,intent(in)::n
    real(dp),intent(in)::theta(:)
    real(dp),allocatable,intent(out)::a(:,:)
    integer::i,j,k
    if(n<0.or.size(theta)/=n*(n-1)/2)error stop 'unpack_amplitudes: shape mismatch'
    allocate(a(n,n));a=0.0_dp;k=0
    do i=1,n-1
      do j=i+1,n
        k=k+1;a(i,j)=theta(k);a(j,i)=-theta(k)
      end do
    end do
  end subroutine

  subroutine pack_amplitudes(a,theta)
    real(dp),intent(in)::a(:,:)
    real(dp),allocatable,intent(out)::theta(:)
    integer::i,j,k,n
    n=size(a,1)
    if(size(a,2)/=n)error stop 'pack_amplitudes: matrix not square'
    if(.not.all(ieee_is_finite(a)))error stop 'pack_amplitudes: nonfinite amplitude'
    if(maxval(abs(a+transpose(a)))>64*epsilon(1.0_dp)*max(1.0_dp,maxval(abs(a)))) &
      error stop 'pack_amplitudes: matrix not antisymmetric'
    allocate(theta(n*(n-1)/2));k=0
    do i=1,n-1
      do j=i+1,n
        k=k+1;theta(k)=a(i,j)
      end do
    end do
  end subroutine

  subroutine evaluate_amplitude(spin,a,logabs,phase,condition,ok,score,used_quad)
    integer,intent(in)::spin(:)
    real(dp),intent(in)::a(:,:)
    real(dp),intent(out)::logabs,phase,condition
    logical,intent(out)::ok
    real(dp),optional,intent(out)::score(:)
    logical,optional,intent(out)::used_quad
    integer::n,h,i,j,k,nu,nd,up(size(spin)/2),down(size(spin)/2)
    integer::iu(size(spin)),id(size(spin))
    real(dp)::m(size(spin)/2,size(spin)/2),gm(size(spin)/2,size(spin)/2)
    real(dp)::p,scale_a,logscale
    logical::quad
    amplitude_calls=amplitude_calls+1_i8
    logabs=-huge(1.0_dp);phase=0;condition=huge(1.0_dp);ok=.false.
    if(present(score))score=0
    if(present(used_quad))used_quad=.false.
    n=size(spin);h=n/2
    if(mod(n,2)/=0.or.h>max_permanent_order.or.h<1)return
    if(size(a,1)/=n.or.size(a,2)/=n)return
    if(any(abs(spin)/=1).or.sum(spin)/=0)return
    if(.not.all(ieee_is_finite(a)))return
    if(maxval(abs(a+transpose(a)))>64*epsilon(1.0_dp)*max(1.0_dp,maxval(abs(a))))return
    if(present(score))then
      if(size(score)/=n*(n-1)/2)return
    end if
    nu=0;nd=0;iu=0;id=0
    do i=1,n
      if(spin(i)==1)then
        nu=nu+1;up(nu)=i;iu(i)=nu
      else
        nd=nd+1;down(nd)=i;id(i)=nd
      end if
    end do
    m=a(up,down)
    if(.not.present(score))then
      call permanent_logphase(m,logabs,phase,condition,ok,quad)
      if(present(used_quad))used_quad=quad
      return
    end if
    call scaled_gradient(m,p,gm,scale_a,condition,ok,quad)
    if(present(used_quad))used_quad=quad
    if(.not.ok)return
    if(p==0.0_dp)then
      ! A certified node has zero sampling weight.  Its logarithmic derivative
      ! is undefined; the zero score is a sentinel and must not be sampled.
      ! Exact-enumeration derivatives at a node use permanent_with_gradient.
      phase=0;return
    end if
    logscale=log(scale_a)
    logabs=log(abs(p))+h*logscale;phase=sign(1.0_dp,p)
    k=0
    do i=1,n-1
      do j=i+1,n
        k=k+1
        if(spin(i)==spin(j))cycle
        if(spin(i)==1)then
          score(k)=(gm(iu(i),id(j))/p)/scale_a
        else
          score(k)=-(gm(iu(j),id(i))/p)/scale_a
        end if
      end do
    end do
    ok=ieee_is_finite(logabs).and.all(ieee_is_finite(score))
    if(.not.ok)gradient_failures=gradient_failures+1_i8
  end subroutine

  subroutine evaluate_scaled_amplitude(spin,a,psi_scaled,deriv_scaled,logscale,condition,ok)
    ! Psi=exp(logscale)*psi_scaled and dPsi/da=exp(logscale)*deriv_scaled.
    ! The scale is numerical only: its parameter dependence is NOT included
    ! in the derivative.  Unlike a logarithmic score, this remains defined at
    ! a certified node and retains any nonzero first derivative there.
    integer,intent(in)::spin(:)
    real(dp),intent(in)::a(:,:)
    real(dp),intent(out)::psi_scaled,deriv_scaled(:),logscale,condition
    logical,intent(out)::ok
    integer::n,h,i,j,k,nu,nd,up(size(spin)/2),down(size(spin)/2)
    integer::iu(size(spin)),id(size(spin))
    real(dp)::m(size(spin)/2,size(spin)/2),gm(size(spin)/2,size(spin)/2),sc
    logical::quad
    amplitude_calls=amplitude_calls+1_i8
    psi_scaled=0;deriv_scaled=0;logscale=0;condition=huge(1.0_dp);ok=.false.
    n=size(spin);h=n/2
    if(mod(n,2)/=0.or.h<1.or.h>max_permanent_order)return
    if(size(a,1)/=n.or.size(a,2)/=n.or.size(deriv_scaled)/=n*(n-1)/2)return
    if(any(abs(spin)/=1).or.sum(spin)/=0)return
    if(.not.all(ieee_is_finite(a)))return
    if(maxval(abs(a+transpose(a)))>64*epsilon(1.0_dp)*max(1.0_dp,maxval(abs(a))))return
    nu=0;nd=0;iu=0;id=0
    do i=1,n
      if(spin(i)==1)then
        nu=nu+1;up(nu)=i;iu(i)=nu
      else
        nd=nd+1;down(nd)=i;id(i)=nd
      end if
    end do
    m=a(up,down)
    call scaled_gradient(m,psi_scaled,gm,sc,condition,ok,quad)
    if(.not.ok)return
    logscale=real(h,dp)*log(sc)
    k=0
    do i=1,n-1
      do j=i+1,n
        k=k+1
        if(spin(i)==spin(j))cycle
        if(spin(i)==1)then
          deriv_scaled(k)=gm(iu(i),id(j))/sc
        else
          deriv_scaled(k)=-gm(iu(j),id(i))/sc
        end if
      end do
    end do
    ok=ieee_is_finite(logscale).and.all(ieee_is_finite(deriv_scaled))
    if(.not.ok)gradient_failures=gradient_failures+1_i8
  end subroutine evaluate_scaled_amplitude

  subroutine evaluate_complex_amplitude(spin,a,logabs,phase,condition,ok)
    ! Reserved extension interface.  Never silently discard imaginary parts.
    integer,intent(in)::spin(:)
    complex(dp),intent(in)::a(:,:)
    real(dp),intent(out)::logabs,condition
    complex(dp),intent(out)::phase
    logical,intent(out)::ok
    logabs=-huge(1.0_dp);condition=huge(1.0_dp)
    phase=cmplx(0.0_dp,0.0_dp,dp);ok=.false.
  end subroutine

  subroutine permanent_with_gradient(a,p,g,condition,ok,used_quad)
    real(dp),intent(in)::a(:,:)
    real(dp),intent(out)::p,g(:,:),condition
    logical,intent(out)::ok
    logical,optional,intent(out)::used_quad
    real(dp)::sc,ps,gs(size(a,1),size(a,2))
    logical::quad
    integer::n,e
    p=0;g=0;ok=.false.;condition=huge(1.0_dp)
    if(present(used_quad))used_quad=.false.
    n=size(a,1)
    if(size(g,1)/=n.or.size(g,2)/=n.or.size(a,2)/=n)return
    call scaled_gradient(a,ps,gs,sc,condition,ok,quad)
    if(.not.ok)return
    if(n==0)then
      p=1;return
    end if
    ! sc is a power of two: SCALE avoids first forming sc**n and performs
    ! the entire rescaling in real64, without a wider intermediate product.
    e=exponent(sc)-1
    p=scale(ps,n*e);g=scale(gs,(n-1)*e)
    ok=ieee_is_finite(p).and.all(ieee_is_finite(g))
    ok=ok.and..not.(p==0.and.ps/=0).and..not.any(g==0.and.gs/=0)
    if(.not.ok)gradient_failures=gradient_failures+1_i8
  end subroutine

  subroutine scaled_gradient(a,p,g,sc,condition,ok,quad)
    ! Factor only balanced connected components of the EXACT support graph.
    ! Each off-block minor is exactly zero for balanced components. Rectangular
    ! components can have nonzero first derivatives at P=0: keep the dense path.
    real(dp),intent(in)::a(:,:)
    real(dp),intent(out)::p,g(:,:),sc,condition
    logical,intent(out)::ok,quad
    integer::n,nc,rc(size(a,1)),cc(size(a,1)),q(2*size(a,1)),seed,head,tail,v,i,j,c,nr,nd,k,ir,jc
    integer::ri(size(a,1),size(a,1)),ci(size(a,1),size(a,1)),sizes(size(a,1))
    real(dp)::b(size(a,1),size(a,2)),bp,bg(size(a,1),size(a,2)),bs,bc
    real(dp)::pv(size(a,1)),gv(size(a,1),size(a,2)),pg,gg(size(a,1),size(a,2)),terms(size(a,1)),condq
    logical::b_ok,b_quad
    n=size(a,1);p=0;g=0;sc=1;condition=huge(1.0_dp);ok=.false.;quad=.false.
    if(.not.block_factorization.or.n<2.or.n>max_permanent_order.or.size(a,2)/=n)then
      call dense_scaled_gradient(a,p,g,sc,condition,ok,quad);return
    end if
    if(.not.all(ieee_is_finite(a)))return
    rc=0;cc=0;nc=0;ri=0;ci=0;sizes=0
    do seed=1,n
      if(rc(seed)/=0)cycle
      nc=nc+1;head=1;tail=1;q(1)=seed;rc(seed)=nc;nr=0;nd=0
      do while(head<=tail)
        v=q(head);head=head+1
        if(v<=n)then
          nr=nr+1;ri(nr,nc)=v
          do j=1,n
            if(a(v,j)==0.or.cc(j)/=0)cycle
            cc(j)=nc;tail=tail+1;q(tail)=n+j
          end do
        else
          j=v-n;nd=nd+1;ci(nd,nc)=j
          do i=1,n
            if(a(i,j)==0.or.rc(i)/=0)cycle
            rc(i)=nc;tail=tail+1;q(tail)=i
          end do
        end if
      end do
      if(nr/=nd)then
        call dense_scaled_gradient(a,p,g,sc,condition,ok,quad);return
      end if
      sizes(nc)=nr
    end do
    if(nc==1)then
      call dense_scaled_gradient(a,p,g,sc,condition,ok,quad);return
    end if
    sc=scale(1.0_dp,exponent(maxval(abs(a)))-1);b=a/sc
    if(any(a/=0.and.b==0))then
      call dense_scaled_gradient(a,p,g,sc,condition,ok,quad);return
    end if
    gv=0;condq=1
    do c=1,nc
      k=sizes(c)
      call dense_scaled_gradient(b(ri(:k,c),ci(:k,c)),bp,bg(:k,:k),bs,bc,b_ok,b_quad)
      if(.not.b_ok)exit
      pv(c)=scale(bp,k*(exponent(bs)-1))
      gv(ri(:k,c),ci(:k,c))=scale(bg(:k,:k),(k-1)*(exponent(bs)-1))
      b_ok=ieee_is_finite(pv(c)).and.all(ieee_is_finite(gv(ri(:k,c),ci(:k,c))))
      b_ok=b_ok.and..not.(pv(c)==0.and.bp/=0).and. &
        .not.any(gv(ri(:k,c),ci(:k,c))==0.and.bg(:k,:k)/=0)
      if(.not.b_ok)exit
      if(bc>1.and.condq>huge(1.0_dp)/bc)then
        condq=huge(1.0_dp)
      else
        condq=condq*bc
      end if
    end do
    if(b_ok)then
      call real64_product(pv(:nc),pg,b_ok);gg=0
      do c=1,nc
        if(.not.b_ok)exit
        k=sizes(c)
        do jc=1,k
          do ir=1,k
            terms(:nc)=pv(:nc);terms(c)=gv(ri(ir,c),ci(jc,c))
            call real64_product(terms(:nc),gg(ri(ir,c),ci(jc,c)),b_ok)
            if(.not.b_ok)exit
          end do
          if(.not.b_ok)exit
        end do
      end do
      if(b_ok.and.ieee_is_finite(pg).and.all(ieee_is_finite(gg)))then
        p=pg;g=gg
        ok=.not.(p==0.and.all(pv(:nc)/=0))
        if(ok)then
          condition=condq;block_gradient_calls=block_gradient_calls+1_i8;return
        end if
      end if
    end if
    block_gradient_fallbacks=block_gradient_fallbacks+1_i8
    call dense_scaled_gradient(a,p,g,sc,condition,ok,quad)
  end subroutine

  subroutine dense_scaled_gradient(a,p,g,sc,condition,ok,quad)
    real(dp),intent(in)::a(:,:)
    real(dp),intent(out)::p,g(:,:),sc,condition
    logical,intent(out)::ok,quad
    real(dp)::b(size(a,1),size(a,2)),pa,ga(size(a,1),size(a,2))
    real(dp)::lref,sref,cref,ldiff,lp
    logical::refok,refquad
    integer::n
    gradient_calls=gradient_calls+1_i8
    n=size(a,1);p=0;g=0;sc=1;condition=huge(1.0_dp);ok=.false.;quad=.false.
    if(n>max_permanent_order.or.size(a,2)/=n)goto 900
    if(.not.all(ieee_is_finite(a)))goto 900
    if(n==0)then
      p=1;condition=1;ok=.true.;return
    end if
    if(maxval(abs(a))>0)sc=scale(1.0_dp,exponent(maxval(abs(a)))-1)
    b=a/sc
    if(any(a/=0.and.b==0))goto 900
    call subset_dp(b,p,g,pa,ga)
    if(.not.ieee_is_finite(p).or..not.all(ieee_is_finite(g)))goto 900
    ! The sampler and raw amplitude use this same canonical scalar permanent.
    ! The shared forward/reverse graph supplies all analytic minors.  Their
    ! real64 disagreement is diagnostic, not a promise of 1e-9 relative error
    ! and not a reason to discard a finite sampled configuration.
    independent_checks=independent_checks+1_i8
    call permanent_logphase(a,lref,sref,cref,refok,refquad)
    if(.not.refok)goto 900
    if(sref==0)then
      ! Only the scalar kernel's exact support/algebraic certificate sets a
      ! node.  Retain nonzero minors at that node for the full-support oracle.
      p=0;condition=1;ok=.true.;certified_node_calls=certified_node_calls+1_i8;return
    end if
    lp=lref-real(n,dp)*log(sc)
    if(.not.ieee_is_finite(lp).or.lp>log(huge(1.0_dp)))goto 900
    ldiff=huge(1.0_dp)
    if(p/=0)then
      if(sign(1.0_dp,p)==sref)ldiff=abs(log(abs(p))-lp)
    end if
    if(ldiff>max(100*kernel_precision_target,128*epsilon(1.0_dp)*abs(lref))) &
      gradient_crosscheck_disagreements=gradient_crosscheck_disagreements+1_i8
    p=sref*exp(lp)
    if(p==0.or..not.ieee_is_finite(p))goto 900
    condition=huge(1.0_dp)
    if(abs(p)>=pa/huge(1.0_dp))condition=max(1.0_dp,pa/abs(p))
    condition=max(condition,cref);ok=.true.;return
900 continue
    gradient_failures=gradient_failures+1_i8
  end subroutine

  subroutine subset_dp(a,p,g,pa,ga)
    real(dp),intent(in)::a(:,:)
    real(dp),intent(out)::p,g(:,:),pa,ga(:,:)
    integer::n,last,mask,bits,j,row,previous
    real(dp)::total,correction,term,adj_value,gcomp(size(g,1),size(g,2))
    n=size(a,1);last=2**n-1
    if(allocated(f))then
      if(ubound(f,1)<last)deallocate(f,fa,adj,adja,adj_comp)
    end if
    if(.not.allocated(f))allocate(f(0:last),fa(0:last),adj(0:last),adja(0:last),adj_comp(0:last))
    f(0:last)=0;fa(0:last)=0;adj(0:last)=0;adja(0:last)=0;adj_comp(0:last)=0
    f(0)=1;fa(0)=1;g=0;ga=0;gcomp=0
    do mask=1,last
      row=popcnt(mask);bits=mask;total=0;correction=0
      do while(bits/=0)
        j=trailz(bits)+1;previous=ibclr(mask,j-1)
        term=a(row,j)*f(previous)
        call compensated_add(total,correction,term)
        fa(mask)=fa(mask)+abs(a(row,j))*fa(previous)
        bits=ibclr(bits,j-1)
      end do
      f(mask)=total+correction
    end do
    p=f(last);pa=fa(last);adj(last)=1;adja(last)=1
    do mask=last,1,-1
      row=popcnt(mask);bits=mask;adj_value=adj(mask)+adj_comp(mask)
      do while(bits/=0)
        j=trailz(bits)+1;previous=ibclr(mask,j-1)
        call compensated_add(g(row,j),gcomp(row,j),adj_value*f(previous))
        ga(row,j)=ga(row,j)+adja(mask)*fa(previous)
        call compensated_add(adj(previous),adj_comp(previous),a(row,j)*adj_value)
        adja(previous)=adja(previous)+abs(a(row,j))*adja(mask)
        bits=ibclr(bits,j-1)
      end do
    end do
    g=g+gcomp
  end subroutine

  pure subroutine real64_product(values,value,ok)
    real(dp),intent(in)::values(:)
    real(dp),intent(out)::value
    logical,intent(out)::ok
    real(dp)::mantissa
    integer::j,exponent_sum,shift
    value=0;ok=.false.
    if(.not.all(ieee_is_finite(values)))return
    if(any(values==0))then
      ok=.true.;return
    end if
    mantissa=1;exponent_sum=0
    do j=1,size(values)
      mantissa=mantissa*fraction(values(j))
      exponent_sum=exponent_sum+exponent(values(j))
      shift=exponent(mantissa)
      mantissa=scale(mantissa,-shift);exponent_sum=exponent_sum+shift
    end do
    value=scale(mantissa,exponent_sum)
    ok=ieee_is_finite(value).and.value/=0
  end subroutine

  pure subroutine compensated_add(total,correction,value)
    real(dp),intent(inout)::total,correction
    real(dp),intent(in)::value
    real(dp)::updated
    updated=total+value
    if(abs(total)>=abs(value))then
      correction=correction+((total-updated)+value)
    else
      correction=correction+((value-updated)+total)
    end if
    total=updated
  end subroutine
end module rvb_amplitude
