module bvmc_permanent_mod
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use bvmc_precision, only : dp, i8
  use rvb_timing, only: timing_start,timing_end,pt_perm
  implicit none
  private
  public :: permanent_logphase, permanent_logphase_dense, permanent_self_test
  public :: certify_integer_zero, certify_two_value_polynomial_zero
  public :: certify_three_value_polynomial_zero
  public :: certify_four_value_polynomial_zero
  public :: certify_rational_polynomial_zero
  integer(i8), public :: permanent_order_histogram(0:62)=0_i8
  integer(i8), public :: positive_dp_calls=0_i8,compressed_dp_calls=0_i8,glynn_calls=0_i8
  integer, public :: largest_positive_dp_order=0,largest_compressed_dp_order=0
  integer, public :: largest_three_value_certificate_order=0
  integer(i8), public :: largest_three_value_certificate_bytes=0_i8
  integer, public :: largest_four_value_certificate_order=0
  integer(i8), public :: largest_four_value_certificate_bytes=0_i8
  integer, public :: largest_rational_certificate_order=0
  integer(i8), public :: largest_rational_certificate_bytes=0_i8

contains

  subroutine permanent_logphase(ain,logabs,phase,condition,ok,used_quad)
    real(dp),intent(in)::ain(:,:)
    real(dp),intent(out)::logabs,phase,condition
    logical,intent(out)::ok
    logical,optional,intent(out)::used_quad
    real(dp)::stamp(2)
    call timing_start(stamp)
    call permanent_logphase_impl(ain,logabs,phase,condition,ok,used_quad)
    call timing_end(pt_perm,stamp)
  end subroutine permanent_logphase

  subroutine permanent_logphase_impl(ain,logabs,phase,condition,ok,used_quad)
    ! Factor only disconnected components of the EXACT nonzero support graph.
    ! No threshold is used here: a small nonzero element connects its vertices.
    ! Row/column permutations do not introduce a sign for a permanent.
    real(dp), intent(in) :: ain(:,:)
    real(dp), intent(out) :: logabs,phase,condition
    logical, intent(out) :: ok
    logical, intent(out), optional :: used_quad
    integer :: row_component(size(ain,1)),col_component(size(ain,2))
    integer :: queue(size(ain,1)+size(ain,2)),rows(size(ain,1)),cols(size(ain,2))
    integer :: n,ncomponent,seed,head,tail,vertex,i,j,ic,nrow,ncol
    real(dp) :: block_logabs,block_phase,block_condition
    real(dp), allocatable :: block(:,:)
    logical :: block_ok,block_quad,any_quad

    n=size(ain,1); logabs=-huge(1.0_dp); phase=0.0_dp
    condition=huge(1.0_dp); ok=.false.; any_quad=.false.
    if (present(used_quad)) used_quad=.false.
    if (size(ain,2)/=n .or. n>62) return
    if (.not.all(ieee_is_finite(ain))) return
    if (n==0) then
      logabs=0.0_dp;phase=1.0_dp;condition=1.0_dp;ok=.true.;return
    end if
    row_component=0;col_component=0;ncomponent=0
    do seed=1,n
      if (row_component(seed)/=0) cycle
      ncomponent=ncomponent+1
      head=1;tail=1;queue(1)=seed;row_component(seed)=ncomponent
      nrow=0;ncol=0
      do while(head<=tail)
        vertex=queue(head);head=head+1
        if (vertex<=n) then
          nrow=nrow+1
          do j=1,n
            if (ain(vertex,j)==0.0_dp .or. col_component(j)/=0) cycle
            col_component(j)=ncomponent;tail=tail+1;queue(tail)=n+j
          end do
        else
          j=vertex-n;ncol=ncol+1
          do i=1,n
            if (ain(i,j)==0.0_dp .or. row_component(i)/=0) cycle
            row_component(i)=ncomponent;tail=tail+1;queue(tail)=i
          end do
        end if
      end do
      if (nrow/=ncol) then
        ! A rectangular support component cannot have a perfect matching.
        ! This is a certified structural node, not a floating-point failure.
        condition=1.0_dp;ok=.true.;return
      end if
    end do
    if (ncomponent==1) then
      call permanent_logphase_dense(ain,logabs,phase,condition,ok,used_quad)
      return
    end if
    logabs=0.0_dp;phase=1.0_dp;condition=1.0_dp
    do ic=1,ncomponent
      nrow=0;ncol=0
      do i=1,n
        if (row_component(i)==ic) then
          nrow=nrow+1;rows(nrow)=i
        end if
        if (col_component(i)==ic) then
          ncol=ncol+1;cols(ncol)=i
        end if
      end do
      allocate(block(nrow,ncol));block=ain(rows(1:nrow),cols(1:ncol))
      call permanent_logphase_dense(block,block_logabs,block_phase,block_condition,block_ok,block_quad)
      deallocate(block)
      any_quad=any_quad.or.block_quad
      if (present(used_quad)) used_quad=any_quad
      if (.not.block_ok) then
        logabs=-huge(1.0_dp);phase=0.0_dp;condition=huge(1.0_dp);return
      end if
      if (block_phase==0.0_dp) then
        logabs=-huge(1.0_dp);phase=0.0_dp;condition=block_condition;ok=.true.;return
      end if
      logabs=logabs+block_logabs;phase=phase*block_phase
      ! The cancellation ratio for the expanded product is the product of
      ! component ratios.  Saturate the diagnostic without overflowing.
      block_condition=max(1.0_dp,block_condition)
      if (condition>huge(1.0_dp)/block_condition) then
        condition=huge(1.0_dp)
      else
        condition=condition*block_condition
      end if
    end do
    ok=ieee_is_finite(logabs).and.ieee_is_finite(condition)
  end subroutine permanent_logphase_impl

  subroutine permanent_logphase_dense(ain,logabs,phase,condition,ok,used_quad)
    real(dp), intent(in) :: ain(:,:)
    real(dp), intent(out) :: logabs,phase,condition
    logical, intent(out) :: ok
    logical, intent(out), optional :: used_quad
    logical :: quad,certified,handled
    integer :: n
    n=size(ain,1)
    if (n>=0.and.n<=62) permanent_order_histogram(n)=permanent_order_histogram(n)+1_i8
    if (present(used_quad)) used_quad=.false.
    call permanent_repeated_dp(ain,logabs,phase,condition,ok,handled)
    if (handled) return
    call permanent_positive_dp(ain,logabs,phase,condition,ok,handled)
    if (handled) return
    glynn_calls=glynn_calls+1_i8
    call permanent_logphase_dense_base(ain,logabs,phase,condition,ok,quad)
    if (present(used_quad)) used_quad=quad
    ! In real64-only mode, a large condition estimate is diagnostic. Exact
    ! symbolic certificates can still identify a node despite a rounded
    ! nonzero residual; a merely small value is never declared to be zero.
    if (.not.ok.or.condition>1.0e10_dp) then
      call certify_integer_zero(ain,certified)
      if (.not.certified) call certify_two_value_polynomial_zero(ain,certified)
      if (.not.certified) call certify_three_value_polynomial_zero(ain,certified)
      if (.not.certified) call certify_four_value_polynomial_zero(ain,certified)
      if (.not.certified) call certify_rational_polynomial_zero(ain,certified)
      if (certified) then
        logabs=-huge(1.0_dp);phase=0.0_dp;condition=1.0_dp;ok=.true.
      end if
    end if
  end subroutine permanent_logphase_dense


  subroutine permanent_positive_dp(ain,logabs,phase,condition,ok,handled)
    ! For a matrix whose signs factor by rows/columns, subset recurrence sums
    ! nonnegative terms. It avoids the artificial inclusion-exclusion
    ! cancellation of Glynn/Ryser. This is the exact permanent recurrence,
    ! evaluated in real64; no elements or spin configurations are discarded.
    real(dp), intent(in) :: ain(:,:)
    real(dp), intent(out) :: logabs,phase,condition
    logical, intent(out) :: ok,handled
    real(dp), allocatable :: a(:,:),values(:)
    real(dp) :: scale,logscale,total,colsign(size(ain,1)),rowsign
    integer :: n,i,j,mask,bits,col,row,nmask
    handled=.false.;ok=.false.;n=size(ain,1)
    if(n<1.or.n>22.or.size(ain,2)/=n) return
    if(.not.all(ieee_is_finite(ain))) return
    allocate(a(n,n));a=ain;colsign=1.0_dp
    ! A row/column sign gauge is exact because only multiplication by +/-1
    ! is used, followed by a strict nonnegative test.
    do j=1,n
      do i=1,n
        if(a(i,j)==0.0_dp)cycle
        colsign(j)=sign(1.0_dp,a(i,j));exit
      end do
      a(:,j)=a(:,j)*colsign(j)
    end do
    phase=product(colsign);logscale=0.0_dp
    do i=1,n
      rowsign=1.0_dp
      do j=1,n
        if(a(i,j)==0.0_dp)cycle
        rowsign=sign(1.0_dp,a(i,j));exit
      end do
      a(i,:)=a(i,:)*rowsign;phase=phase*rowsign
      if(any(a(i,:)<0.0_dp))return
      scale=maxval(a(i,:))
      if(scale==0.0_dp)then
        logabs=-huge(1.0_dp);phase=0.0_dp;condition=1.0_dp
        ok=.true.;handled=.true.;return
      end if
      a(i,:)=a(i,:)/scale;logscale=logscale+log(scale)
    end do
    nmask=2**n;allocate(values(0:nmask-1));values(0)=1.0_dp
    do mask=1,nmask-1
      row=popcnt(mask);bits=mask;total=0.0_dp
      do while(bits/=0)
        col=trailz(bits)+1
        total=total+a(row,col)*values(ibclr(mask,col-1))
        bits=ibclr(bits,col-1)
      end do
      values(mask)=total
    end do
    total=values(nmask-1)
    ! A floating underflow is not a certified node. Try the independent
    ! compensated real64 route instead of turning it into zero.
    if(total<=0.0_dp.or..not.ieee_is_finite(total)) return
    logabs=log(total)+logscale;condition=1.0_dp;ok=ieee_is_finite(logabs)
    handled=ok
    if(handled)then
      positive_dp_calls=positive_dp_calls+1_i8
      largest_positive_dp_order=max(largest_positive_dp_order,n)
    end if
  end subroutine permanent_positive_dp

  subroutine permanent_repeated_dp(ain,logabs,phase,condition,ok,handled)
    ! Group only bitwise-equal ORIGINAL rows or columns. A state records how
    ! many labeled columns of each group were used. Multiplicity q(g) is
    ! essential: omitting it would compute a different wavefunction.
    ! For 32 equal columns this has 33 states and gives 32!*prod(row).
    real(dp), intent(in) :: ain(:,:)
    real(dp), intent(out) :: logabs,phase,condition
    logical, intent(out) :: ok,handled
    integer, parameter :: max_states=2**22
    integer :: n,ngcol,ngrow,i,j,g,h,state,row,ng,previous,alloc_status
    integer :: repcol(size(ain,1)),reprow(size(ain,1)),ncol(size(ain,1)),nrow(size(ain,1))
    integer :: representatives(size(ain,1)),multiplicity(size(ain,1))
    integer :: strides(size(ain,1)),radix(size(ain,1)),q(size(ain,1))
    integer(i8) :: statescol,statesrow,nstates64
    logical :: transpose_rows
    real(dp), allocatable :: a(:,:),values(:),magnitudes(:)
    real(dp) :: scale,logscale,total,absolute,y,t,correction,term
    handled=.false.;ok=.false.;n=size(ain,1)
    if(n<2.or.n>62.or.size(ain,2)/=n)return
    if(.not.all(ieee_is_finite(ain)))return
    ngcol=0;ngrow=0;ncol=0;nrow=0
    do j=1,n
      g=0
      do h=1,ngcol
        if(all(ain(:,j)==ain(:,repcol(h))))then
          g=h;exit
        end if
      end do
      if(g==0)then
        ngcol=ngcol+1;g=ngcol;repcol(g)=j
      end if
      ncol(g)=ncol(g)+1
      g=0
      do h=1,ngrow
        if(all(ain(j,:)==ain(reprow(h),:)))then
          g=h;exit
        end if
      end do
      if(g==0)then
        ngrow=ngrow+1;g=ngrow;reprow(g)=j
      end if
      nrow(g)=nrow(g)+1
    end do
    if(ngcol==n.and.ngrow==n)return
    statescol=1_i8;statesrow=1_i8
    do g=1,ngcol
      if(statescol>max_states/int(ncol(g)+1,i8))then
        statescol=int(max_states,i8)+1_i8;exit
      end if
      statescol=statescol*int(ncol(g)+1,i8)
    end do
    do g=1,ngrow
      if(statesrow>max_states/int(nrow(g)+1,i8))then
        statesrow=int(max_states,i8)+1_i8;exit
      end if
      statesrow=statesrow*int(nrow(g)+1,i8)
    end do
    transpose_rows=statesrow<statescol
    if(transpose_rows)then
      ng=ngrow;representatives=reprow;multiplicity=nrow;nstates64=statesrow
    else
      ng=ngcol;representatives=repcol;multiplicity=ncol;nstates64=statescol
    end if
    if(nstates64>max_states)return
    allocate(a(n,ng));logscale=0.0_dp
    do g=1,ng
      if(transpose_rows)then
        a(:,g)=ain(representatives(g),:)
      else
        a(:,g)=ain(:,representatives(g))
      end if
    end do
    do i=1,n
      scale=maxval(abs(a(i,:)))
      if(scale==0.0_dp)then
        logabs=-huge(1.0_dp);phase=0.0_dp;condition=1.0_dp
        ok=.true.;handled=.true.;return
      end if
      a(i,:)=a(i,:)/scale;logscale=logscale+log(scale)
    end do
    strides(1)=1;radix(1:ng)=multiplicity(1:ng)+1
    do g=2,ng
      strides(g)=strides(g-1)*radix(g-1)
    end do
    allocate(values(0:int(nstates64)-1),magnitudes(0:int(nstates64)-1),stat=alloc_status)
    if(alloc_status/=0)return
    values(0)=1.0_dp;magnitudes(0)=1.0_dp
    do state=1,int(nstates64)-1
      do g=1,ng
        q(g)=modulo(state/strides(g),radix(g))
      end do
      row=sum(q(1:ng));total=0.0_dp;absolute=0.0_dp;correction=0.0_dp
      do g=1,ng
        if(q(g)==0)cycle
        previous=state-strides(g)
        term=real(q(g),dp)*a(row,g)*values(previous)
        y=term-correction;t=total+y;correction=(t-total)-y;total=t
        absolute=absolute+real(q(g),dp)*abs(a(row,g))*magnitudes(previous)
      end do
      values(state)=total;magnitudes(state)=absolute
    end do
    total=values(int(nstates64)-1);absolute=magnitudes(int(nstates64)-1)
    if(total==0.0_dp.or..not.ieee_is_finite(total).or..not.ieee_is_finite(absolute))return
    condition=huge(1.0_dp)
    if(abs(total)>=absolute/huge(1.0_dp))condition=max(1.0_dp,absolute/abs(total))
    logabs=log(abs(total))+logscale;phase=sign(1.0_dp,total)
    ok=ieee_is_finite(logabs);handled=ok
    if(handled)then
      compressed_dp_calls=compressed_dp_calls+1_i8
      largest_compressed_dp_order=max(largest_compressed_dp_order,n)
    end if
  end subroutine permanent_repeated_dp

  subroutine certify_integer_zero(ain,certified)
    ! A fallback only for uncertain evaluations of EXACT integer matrices.
    ! Every degree-k subset-DP partial sum (and the sum of term magnitudes)
    ! is bounded by k!*M**k, M=max|a_ij|.  Certify the n!*M**n bound using
    ! guarded integer arithmetic before allocating or performing the DP.
    ! No rounding or thresholding of a noninteger matrix is permitted.
    real(dp), intent(in) :: ain(:,:)
    logical, intent(out) :: certified
    integer(i8), allocatable :: a(:,:),values(:)
    integer(i8) :: largest,bound,term,previous,entry
    integer :: n,k,mask,row,col,nmask
    certified=.false.;n=size(ain,1)
    if (size(ain,2)/=n.or.n<1.or.n>62) return
    if (.not.all(ieee_is_finite(ain))) return
    if (any(ain/=aint(ain))) return
    ! The conservative conversion bound lies strictly inside int64 range.
    if (maxval(abs(ain))>real(huge(1_i8)/2_i8,dp)) return
    largest=int(maxval(abs(ain)),i8)
    if (largest==0_i8) then
      certified=.true.;return
    end if
    bound=1_i8
    do k=1,n
      if (bound>huge(1_i8)/largest) return
      bound=bound*largest
      if (bound>huge(1_i8)/int(k,i8)) return
      bound=bound*int(k,i8)
    end do
    ! For M>=1 the bound can pass only through n=20, so this shift and
    ! allocation are also bounded (at most 2**20 int64 values).
    nmask=2**n
    allocate(a(n,n),values(0:nmask-1));a=int(ain,i8)
    values=0_i8;values(0)=1_i8
    do mask=1,nmask-1
      row=popcnt(mask)
      do col=1,n
        if (.not.btest(mask,col-1)) cycle
        previous=values(ibclr(mask,col-1));entry=a(row,col)
        if (entry==0_i8.or.previous==0_i8) cycle
        if (abs(previous)>huge(1_i8)/abs(entry)) return
        term=entry*previous
        if (term>0_i8) then
          if (values(mask)>huge(1_i8)-term) return
        else
          if (values(mask)<-huge(1_i8)-term) return
        end if
        values(mask)=values(mask)+term
      end do
    end do
    ! A nonzero integer result does not silently relax the prior numerical
    ! reliability criterion.  Only an exact zero is certified by this path.
    certified=values(nmask-1)==0_i8
  end subroutine certify_integer_zero

  subroutine certify_two_value_polynomial_zero(ain,certified)
    ! Restricted symbolic certificate: every original matrix entry must be
    ! exactly 0,+/-a,+/-b, classified BEFORE any floating-point division.
    ! The permanent is a**n times an integer polynomial in b/a.  If every
    ! coefficient is exactly zero, the amplitude vanishes for any a,b.
    ! Never infer a node from an approximately zero polynomial evaluation.
    real(dp), intent(in) :: ain(:,:)
    logical, intent(out) :: certified
    integer(i8), allocatable :: coefficients(:,:)
    integer, allocatable :: powers(:,:),signs(:,:)
    real(dp) :: value,first_value,second_value
    integer(i8) :: bound,term
    integer :: n,i,j,mask,row,col,degree,shift,nmask,previous
    certified=.false.;n=size(ain,1)
    if (size(ain,2)/=n.or.n<1.or.n>20) return
    if (.not.all(ieee_is_finite(ain))) return
    allocate(powers(n,n),signs(n,n));powers=0;signs=0
    first_value=0.0_dp;second_value=0.0_dp
    do j=1,n
      do i=1,n
        value=abs(ain(i,j))
        if (value==0.0_dp) cycle
        signs(i,j)=merge(1,-1,ain(i,j)>0.0_dp)
        if (first_value==0.0_dp) first_value=value
        if (value==first_value) cycle
        if (second_value==0.0_dp) second_value=value
        if (value/=second_value) return
        powers(i,j)=1
      end do
    end do
    ! Each coefficient and every intermediate partial sum is bounded by
    ! the number of degree-k permutations, k!, regardless of a and b.
    bound=1_i8
    do i=1,n
      if (bound>huge(1_i8)/int(i,i8)) return
      bound=bound*int(i,i8)
    end do
    nmask=2**n
    allocate(coefficients(0:n,0:nmask-1));coefficients=0_i8
    coefficients(0,0)=1_i8
    do mask=1,nmask-1
      row=popcnt(mask)
      do col=1,n
        if (.not.btest(mask,col-1).or.signs(row,col)==0) cycle
        previous=ibclr(mask,col-1);shift=powers(row,col)
        do degree=0,row-1
          term=int(signs(row,col),i8)*coefficients(degree,previous)
          if (term>0_i8) then
            if (coefficients(degree+shift,mask)>huge(1_i8)-term) return
          else
            if (coefficients(degree+shift,mask)<-huge(1_i8)-term) return
          end if
          coefficients(degree+shift,mask)=coefficients(degree+shift,mask)+term
        end do
      end do
    end do
    certified=all(coefficients(:,nmask-1)==0_i8)
  end subroutine certify_two_value_polynomial_zero

  subroutine certify_three_value_polynomial_zero(ain,certified)
    ! The same exact-node certificate for <=3 original absolute magnitudes.
    ! It uses a polynomial in TWO INDEPENDENT symbols: no inferred relation
    ! between magnitudes can turn a nonzero amplitude into a certified node.
    ! Coefficients occupy the compact triangular set p>=0,q>=0,p+q<=n.
    real(dp), intent(in) :: ain(:,:)
    logical, intent(out) :: certified
    integer(i8), parameter :: memory_limit=512_i8*1024_i8*1024_i8
    integer(i8), allocatable :: coefficients(:,:)
    integer, allocatable :: powers(:,:),signs(:,:)
    real(dp) :: value,magnitudes(3)
    integer(i8) :: bound,term,memory_bytes
    integer :: n,i,j,k,nvalue,label,mask,row,col,p,q,shiftp,shiftq,nmask,ncoeff,previous,src,dst,alloc_status
    certified=.false.;n=size(ain,1)
    if (size(ain,2)/=n.or.n<1.or.n>18) return
    if (.not.all(ieee_is_finite(ain))) return
    allocate(powers(n,n),signs(n,n));powers=0;signs=0
    magnitudes=0.0_dp;nvalue=0
    do j=1,n
      do i=1,n
        value=abs(ain(i,j))
        if (value==0.0_dp) cycle
        signs(i,j)=merge(1,-1,ain(i,j)>0.0_dp);label=0
        do k=1,nvalue
          if (value==magnitudes(k)) then
            label=k;exit
          end if
        end do
        if (label==0) then
          if (nvalue==3) return
          nvalue=nvalue+1;label=nvalue;magnitudes(label)=value
        end if
        powers(i,j)=label-1
      end do
    end do
    bound=1_i8
    do i=1,n
      if (bound>huge(1_i8)/int(i,i8)) return
      bound=bound*int(i,i8)
    end do
    nmask=2**n;ncoeff=(n+1)*(n+2)/2
    memory_bytes=int(nmask,i8)*int(ncoeff,i8)*int(storage_size(1_i8)/8,i8)
    if (memory_bytes>memory_limit) return
    allocate(coefficients(0:ncoeff-1,0:nmask-1),stat=alloc_status)
    if (alloc_status/=0) return
    largest_three_value_certificate_order=max(largest_three_value_certificate_order,n)
    largest_three_value_certificate_bytes=max(largest_three_value_certificate_bytes,memory_bytes)
    coefficients=0_i8;coefficients(0,0)=1_i8
    do mask=1,nmask-1
      row=popcnt(mask)
      do col=1,n
        if (.not.btest(mask,col-1).or.signs(row,col)==0) cycle
        previous=ibclr(mask,col-1)
        shiftp=merge(1,0,powers(row,col)==1);shiftq=merge(1,0,powers(row,col)==2)
        do q=0,row-1
          do p=0,row-1-q
            src=q*(n+1)-q*(q-1)/2+p
            dst=(q+shiftq)*(n+1)-(q+shiftq)*(q+shiftq-1)/2+p+shiftp
            term=int(signs(row,col),i8)*coefficients(src,previous)
            if (term>0_i8) then
              if (coefficients(dst,mask)>huge(1_i8)-term) return
            else
              if (coefficients(dst,mask)<-huge(1_i8)-term) return
            end if
            coefficients(dst,mask)=coefficients(dst,mask)+term
          end do
        end do
      end do
    end do
    certified=all(coefficients(:,nmask-1)==0_i8)
  end subroutine certify_three_value_polynomial_zero

  subroutine certify_four_value_polynomial_zero(ain,certified)
    ! At most four EXACT original magnitudes give a polynomial in three
    ! independent symbols.  Keep only the tetrahedron p+q+r<=n.  This path
    ! never evaluates the polynomial at approximate numerical parameters:
    ! only an identically zero integer coefficient table certifies a node.
    real(dp), intent(in) :: ain(:,:)
    logical, intent(out) :: certified
    integer(i8), parameter :: memory_limit=512_i8*1024_i8*1024_i8
    integer(i8), allocatable :: coefficients(:,:)
    integer, allocatable :: powers(:,:),signs(:,:),index(:,:,:)
    real(dp) :: value,magnitudes(4)
    integer(i8) :: bound,term,memory_bytes
    integer :: n,i,j,k,nvalue,label,mask,row,col,p,q,r,shiftp,shiftq,shiftr,nmask,ncoeff
    integer :: previous,src,dst,alloc_status,counter
    certified=.false.;n=size(ain,1)
    if (size(ain,2)/=n.or.n<1.or.n>18) return
    if (.not.all(ieee_is_finite(ain))) return
    allocate(powers(n,n),signs(n,n));powers=0;signs=0
    magnitudes=0.0_dp;nvalue=0
    do j=1,n
      do i=1,n
        value=abs(ain(i,j))
        if (value==0.0_dp) cycle
        signs(i,j)=merge(1,-1,ain(i,j)>0.0_dp);label=0
        do k=1,nvalue
          if (value==magnitudes(k)) then
            label=k;exit
          end if
        end do
        if (label==0) then
          if (nvalue==4) return
          nvalue=nvalue+1;label=nvalue;magnitudes(label)=value
        end if
        powers(i,j)=label-1
      end do
    end do
    bound=1_i8
    do i=1,n
      if (bound>huge(1_i8)/int(i,i8)) return
      bound=bound*int(i,i8)
    end do
    nmask=2**n;ncoeff=(n+1)*(n+2)*(n+3)/6
    memory_bytes=int(nmask,i8)*int(ncoeff,i8)*int(storage_size(1_i8)/8,i8)
    if (memory_bytes>memory_limit) return
    allocate(coefficients(0:ncoeff-1,0:nmask-1),stat=alloc_status)
    if (alloc_status/=0) return
    allocate(index(0:n,0:n,0:n));index=-1;counter=0
    do r=0,n
      do q=0,n-r
        do p=0,n-q-r
          index(p,q,r)=counter;counter=counter+1
        end do
      end do
    end do
    largest_four_value_certificate_order=max(largest_four_value_certificate_order,n)
    largest_four_value_certificate_bytes=max(largest_four_value_certificate_bytes,memory_bytes)
    coefficients=0_i8;coefficients(0,0)=1_i8
    do mask=1,nmask-1
      row=popcnt(mask)
      do col=1,n
        if (.not.btest(mask,col-1).or.signs(row,col)==0) cycle
        previous=ibclr(mask,col-1)
        shiftp=merge(1,0,powers(row,col)==1);shiftq=merge(1,0,powers(row,col)==2)
        shiftr=merge(1,0,powers(row,col)==3)
        do r=0,row-1
          do q=0,row-1-r
            do p=0,row-1-q-r
              src=index(p,q,r);dst=index(p+shiftp,q+shiftq,r+shiftr)
              term=int(signs(row,col),i8)*coefficients(src,previous)
              if (term>0_i8) then
                if (coefficients(dst,mask)>huge(1_i8)-term) return
              else
                if (coefficients(dst,mask)<-huge(1_i8)-term) return
              end if
              coefficients(dst,mask)=coefficients(dst,mask)+term
            end do
          end do
        end do
      end do
    end do
    certified=all(coefficients(:,nmask-1)==0_i8)
  end subroutine certify_four_value_polynomial_zero

  subroutine certify_rational_polynomial_zero(ain,certified)
    ! Group <=4 original magnitudes only through EXACT small rational ratios.
    ! Binary64 significands are recovered as int64 integers. Multiplication
    ! by p,q<=16 fits in 57 bits, so equality needs no wider floating kind.
    ! This remains an exact input relation, never a floating tolerance.
    real(dp), intent(in) :: ain(:,:)
    logical, intent(out) :: certified
    integer(i8), parameter :: memory_limit=512_i8*1024_i8*1024_i8
    real(dp) :: magnitudes(4),value
    integer :: n,nvalue,i,j,k,label,p,q,r,head,tail,queue(4),ngroup
    integer :: group(4),edge_num(4,4),edge_den(4,4)
    integer(i8) :: numerator(4),denominator(4),lcm(4),weight(4),gcdv,aa,bb,remainder
    integer(i8) :: bound,rowmax,term,previous_value,memory_bytes
    integer, allocatable :: powers(:,:),index(:,:,:)
    integer(i8), allocatable :: signed_weights(:,:),coefficients(:,:)
    integer :: mask,nmask,ncoeff,row,col,degreep,degreeq,degreer,shiftp,shiftq,shiftr
    integer :: previous,src,dst,alloc_status,counter,maxp,maxq,maxr
    logical :: found
    certified=.false.;n=size(ain,1)
    if (size(ain,2)/=n.or.n<1.or.n>18) return
    if (.not.all(ieee_is_finite(ain))) return
    magnitudes=0.0_dp;nvalue=0
    do j=1,n
      do i=1,n
        value=abs(ain(i,j))
        if (value==0.0_dp) cycle
        found=.false.
        do k=1,nvalue
          if (value==magnitudes(k)) found=.true.
        end do
        if (found) cycle
        if (nvalue==4) return
        nvalue=nvalue+1;magnitudes(nvalue)=value
      end do
    end do
    if (nvalue<2) return
    edge_num=0;edge_den=0
    do i=1,nvalue
      do j=i+1,nvalue
        found=.false.
        do p=1,16
          do q=1,16
            if (exact_small_multiple_equal(p,magnitudes(i),q,magnitudes(j))) then
              edge_num(i,j)=p;edge_den(i,j)=q
              edge_num(j,i)=q;edge_den(j,i)=p;found=.true.;exit
            end if
          end do
          if (found) exit
        end do
      end do
    end do
    group=0;numerator=1_i8;denominator=1_i8;ngroup=0
    do i=1,nvalue
      if (group(i)/=0) cycle
      ngroup=ngroup+1;group(i)=ngroup;head=1;tail=1;queue(1)=i
      do while(head<=tail)
        j=queue(head);head=head+1
        do k=1,nvalue
          if (edge_num(j,k)==0.or.group(k)/=0) cycle
          if (numerator(j)>huge(1_i8)/int(edge_num(j,k),i8)) return
          if (denominator(j)>huge(1_i8)/int(edge_den(j,k),i8)) return
          numerator(k)=numerator(j)*int(edge_num(j,k),i8)
          denominator(k)=denominator(j)*int(edge_den(j,k),i8)
          aa=numerator(k);bb=denominator(k)
          do while(bb/=0_i8)
            remainder=modulo(aa,bb);aa=bb;bb=remainder
          end do
          numerator(k)=numerator(k)/aa;denominator(k)=denominator(k)/aa
          group(k)=ngroup;tail=tail+1;queue(tail)=k
        end do
      end do
    end do
    if (ngroup==nvalue) return ! No new exact relation beyond earlier certificates.
    lcm=1_i8
    do i=1,nvalue
      aa=lcm(group(i));bb=denominator(i)
      do while(bb/=0_i8)
        remainder=modulo(aa,bb);aa=bb;bb=remainder
      end do
      gcdv=aa
      if (lcm(group(i))/gcdv>huge(1_i8)/denominator(i)) return
      lcm(group(i))=(lcm(group(i))/gcdv)*denominator(i)
    end do
    do i=1,nvalue
      aa=lcm(group(i))/denominator(i)
      if (numerator(i)>huge(1_i8)/aa) return
      weight(i)=numerator(i)*aa
    end do
    allocate(powers(n,n),signed_weights(n,n));powers=0;signed_weights=0_i8
    do j=1,n
      do i=1,n
        value=abs(ain(i,j))
        if (value==0.0_dp) cycle
        do label=1,nvalue
          if (value==magnitudes(label)) exit
        end do
        powers(i,j)=group(label)-1
        signed_weights(i,j)=merge(weight(label),-weight(label),ain(i,j)>0.0_dp)
      end do
    end do
    ! Degree-k coefficients are bounded by k!*product(first k row maxima).
    ! Every nonzero row maximum is >=1, so the final bound also bounds each
    ! intermediate DP partial sum and every individual multiplication term.
    bound=1_i8
    do i=1,n
      rowmax=maxval(abs(signed_weights(i,:)))
      if (rowmax==0_i8) then
        certified=.true.;return
      end if
      if (bound>huge(1_i8)/rowmax) return
      bound=bound*rowmax
      if (bound>huge(1_i8)/int(i,i8)) return
      bound=bound*int(i,i8)
    end do
    nmask=2**n
    select case(ngroup)
    case(1);ncoeff=1
    case(2);ncoeff=n+1
    case(3);ncoeff=(n+1)*(n+2)/2
    case(4);ncoeff=(n+1)*(n+2)*(n+3)/6
    end select
    memory_bytes=int(nmask,i8)*int(ncoeff,i8)*int(storage_size(1_i8)/8,i8)
    if (memory_bytes>memory_limit) return
    allocate(coefficients(0:ncoeff-1,0:nmask-1),stat=alloc_status)
    if (alloc_status/=0) return
    allocate(index(0:n,0:n,0:n));index=-1;counter=0
    maxr=merge(n,0,ngroup>=4)
    do r=0,maxr
      maxq=merge(n-r,0,ngroup>=3)
      do q=0,maxq
        maxp=merge(n-q-r,0,ngroup>=2)
        do p=0,maxp
          index(p,q,r)=counter;counter=counter+1
        end do
      end do
    end do
    largest_rational_certificate_order=max(largest_rational_certificate_order,n)
    largest_rational_certificate_bytes=max(largest_rational_certificate_bytes,memory_bytes)
    coefficients=0_i8;coefficients(0,0)=1_i8
    do mask=1,nmask-1
      row=popcnt(mask)
      do col=1,n
        if (.not.btest(mask,col-1).or.signed_weights(row,col)==0_i8) cycle
        previous=ibclr(mask,col-1)
        shiftp=merge(1,0,powers(row,col)==1);shiftq=merge(1,0,powers(row,col)==2)
        shiftr=merge(1,0,powers(row,col)==3)
        maxr=merge(row-1,0,ngroup>=4)
        do degreer=0,maxr
          maxq=merge(row-1-degreer,0,ngroup>=3)
          do degreeq=0,maxq
            maxp=merge(row-1-degreeq-degreer,0,ngroup>=2)
            do degreep=0,maxp
              src=index(degreep,degreeq,degreer)
              dst=index(degreep+shiftp,degreeq+shiftq,degreer+shiftr)
              previous_value=coefficients(src,previous)
              if (abs(previous_value)>huge(1_i8)/abs(signed_weights(row,col))) return
              term=signed_weights(row,col)*previous_value
              if (term>0_i8) then
                if (coefficients(dst,mask)>huge(1_i8)-term) return
              else
                if (coefficients(dst,mask)<-huge(1_i8)-term) return
              end if
              coefficients(dst,mask)=coefficients(dst,mask)+term
            end do
          end do
        end do
      end do
    end do
    certified=all(coefficients(:,nmask-1)==0_i8)
  end subroutine certify_rational_polynomial_zero

  subroutine permanent_logphase_dense_base(ain,logabs,phase,condition,ok,used_quad)
    ! Glynn's formula with Gray-code row-sign updates.  Row scaling prevents
    ! overflow/underflow; logabs therefore remains safe in Metropolis ratios.
    real(dp), intent(in) :: ain(:,:)
    real(dp), intent(out) :: logabs,phase,condition
    logical, intent(out) :: ok
    logical, intent(out), optional :: used_quad
    real(dp), allocatable :: a(:,:),colsum(:)
    real(dp) :: rowscale,logscale,term,total,correction,y,t,sumabs
    integer(i8) :: nterm,step,gray,newgray,diff
    integer :: n,i,j,bit,row
    real(dp) :: delta

    if (present(used_quad)) used_quad=.false.
    n=size(ain,1); logabs=-huge(1.0_dp); phase=0.0_dp
    condition=huge(1.0_dp); ok=.false.
    if (size(ain,2)/=n .or. n>62) return
    if (.not.all(ieee_is_finite(ain))) return
    if (n==0) then
      logabs=0.0_dp;phase=1.0_dp;condition=1.0_dp;ok=.true.;return
    end if
    allocate(a(n,n),colsum(n)); a=transpose(ain); logscale=0.0_dp
    do i=1,n
      rowscale=maxval(abs(a(:,i)))
      if (rowscale==0.0_dp) then
        condition=1.0_dp; ok=.true.; return
      end if
      a(:,i)=a(:,i)/rowscale
      logscale=logscale+log(rowscale)
    end do
    if (n==1) then
      if (a(1,1)==0.0_dp) then
        condition=1.0_dp; ok=.true.; return
      end if
      logabs=log(abs(a(1,1)))+logscale; phase=sign(1.0_dp,a(1,1))
      condition=1.0_dp; ok=.true.; return
    end if

    colsum=sum(a,dim=2)
    total=0.0_dp; correction=0.0_dp; sumabs=0.0_dp
    nterm=shiftl(1_i8,n-1); gray=0_i8; delta=1.0_dp
    do step=0_i8,nterm-1_i8
      term=delta
      do j=1,n
        term=term*colsum(j)
      end do
      y=term-correction; t=total+y; correction=(t-total)-y; total=t
      sumabs=sumabs+abs(term)
      if (step==nterm-1_i8) exit
      newgray=ieor(step+1_i8,shiftr(step+1_i8,1))
      diff=ieor(gray,newgray); bit=trailz(diff); row=bit+2
      if (btest(newgray,bit)) then
        colsum=colsum-2.0_dp*a(:,row)
      else
        colsum=colsum+2.0_dp*a(:,row)
      end if
      delta=-delta; gray=newgray
    end do
    ! A finite nonzero compensated binary64 result is retained even when
    ! its condition estimate exceeds the old selective-precision threshold.
    ! Exact zero is resolved by the caller's symbolic certificates. No
    ! roundoff threshold is used to invent a zero-amplitude configuration.
    if (.not.ieee_is_finite(total).or..not.ieee_is_finite(sumabs))return
    if(total==0.0_dp)return
    logabs=log(abs(total))-real(n-1,dp)*log(2.0_dp)+logscale
    phase=sign(1.0_dp,total);condition=huge(1.0_dp)
    if(abs(total)>=sumabs/huge(1.0_dp))condition=max(1.0_dp,sumabs/abs(total))
    ok=ieee_is_finite(logabs)
  end subroutine permanent_logphase_dense_base

  pure logical function exact_small_multiple_equal(p,a,q,b) result(equal)
    ! For positive finite binary64 a,b, a=m_a*2**e_a with m_a an exact
    ! <=53-bit integer. p,q<=16 keep the products strictly inside int64.
    integer,intent(in)::p,q
    real(dp),intent(in)::a,b
    integer(i8)::ma,mb
    integer::ea,eb,za,zb
    equal=.false.
    if(a<=0.0_dp.or.b<=0.0_dp.or.p<1.or.p>16.or.q<1.or.q>16)return
    if(.not.ieee_is_finite(a).or..not.ieee_is_finite(b))return
    if(radix(a)/=2.or.digits(a)>53)return
    ma=int(scale(fraction(a),digits(a)),i8)*int(p,i8)
    mb=int(scale(fraction(b),digits(b)),i8)*int(q,i8)
    ea=exponent(a)-digits(a);eb=exponent(b)-digits(b)
    za=trailz(ma);zb=trailz(mb)
    ma=shiftr(ma,za);mb=shiftr(mb,zb);ea=ea+za;eb=eb+zb
    equal=ma==mb.and.ea==eb
  end function exact_small_multiple_equal


  recursive function permanent_bruteforce(a,row,used) result(value)
    real(dp), intent(in) :: a(:,:)
    integer, intent(in) :: row
    logical, intent(inout) :: used(:)
    real(dp) :: value
    integer :: j
    if (row>size(a,1)) then
      value=1.0_dp; return
    end if
    value=0.0_dp
    do j=1,size(a,2)
      if (.not.used(j)) then
        used(j)=.true.
        value=value+a(row,j)*permanent_bruteforce(a,row+1,used)
        used(j)=.false.
      end if
    end do
  end function permanent_bruteforce

  subroutine permanent_self_test(passed)
    logical, intent(out) :: passed
    real(dp) :: a(4,4),logabs,phase,condition,p1,p2
    logical :: ok,used(4)
    integer :: i,j
    do j=1,4
      do i=1,4
        a(i,j)=sin(real(3*i+5*j,dp))+0.17_dp*real(i-j,dp)
      end do
    end do
    used=.false.; p1=permanent_bruteforce(a,1,used)
    call permanent_logphase(a,logabs,phase,condition,ok)
    p2=phase*exp(logabs)
    passed=ok .and. condition>=1.0_dp .and. &
         abs(p1-p2)<=2.0e-12_dp*max(1.0_dp,abs(p1))
  end subroutine permanent_self_test

end module bvmc_permanent_mod
