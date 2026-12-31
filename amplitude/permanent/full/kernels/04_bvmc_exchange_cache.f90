module bvmc_exchange_cache_mod
  ! Exact A/B factorization and shared first permanental minors. No support
  ! threshold, determinant inverse, or approximate spin/amplitude is used.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use bvmc_precision, only: dp,i8
  use bvmc_model_mod, only: square_model_t
  implicit none
  private
  integer,parameter :: MAX_SITE=44,MAX_BLOCK=14
  real(dp),parameter :: CONDITION_LIMIT=1.e5_dp
  type,public :: exchange_cache_t
    logical :: attempted=.false.,valid=.false.
    real(dp) :: logamp(MAX_SITE,MAX_SITE)=0,phase(MAX_SITE,MAX_SITE)=0
    real(dp) :: condition=1
  end type
  integer(i8),public :: exchange_cache_builds=0,exchange_cache_successes=0,exchange_cache_hits=0
  public :: build_exchange_cache,bipartite_weighted_energy,first_minors
contains
  subroutine first_minors(a,p,g,pabs,gabs)
    real(dp),intent(in) :: a(:,:)
    real(dp),intent(out) :: p,g(:,:),pabs,gabs(:,:)
    real(dp),allocatable :: f(:),fa(:),adj(:),adja(:)
    integer :: n,last,mask,row,bits,j,previous
    n=size(a,1);last=2**n-1
    allocate(f(0:last),fa(0:last),adj(0:last),adja(0:last))
    f=0;fa=0;f(0)=1;fa(0)=1;adj=0;adja=0;g=0;gabs=0
    do mask=1,last
      row=popcnt(mask);bits=mask
      do while(bits/=0)
        j=trailz(bits)+1;previous=ibclr(mask,j-1)
        f(mask)=f(mask)+a(row,j)*f(previous)
        fa(mask)=fa(mask)+abs(a(row,j))*fa(previous)
        bits=ibclr(bits,j-1)
      end do
    end do
    p=f(last);pabs=fa(last);adj(last)=1;adja(last)=1
    ! Reverse differentiation of the subset recurrence yields every
    ! d perm(A)/d A_ij = perm(A with row i and column j deleted).
    do mask=last,1,-1
      row=popcnt(mask);bits=mask
      do while(bits/=0)
        j=trailz(bits)+1;previous=ibclr(mask,j-1)
        g(row,j)=g(row,j)+adj(mask)*f(previous)
        gabs(row,j)=gabs(row,j)+adja(mask)*fa(previous)
        adj(previous)=adj(previous)+a(row,j)*adj(mask)
        adja(previous)=adja(previous)+abs(a(row,j))*adja(mask)
        bits=ibclr(bits,j-1)
      end do
    end do
  end subroutine

  logical function stable(value,bound)
    real(dp),intent(in) :: value,bound
    stable=.false.
    if(.not.ieee_is_finite(value).or..not.ieee_is_finite(bound))return
    if(bound==0._dp)then
      stable=value==0._dp
    else
      stable=abs(value)>tiny(1._dp)*100.and.bound<=CONDITION_LIMIT*abs(value)
    end if
  end function

  subroutine bordered(pair,scale,rows,cols,p,g,pabs,gabs,newrow,newcol,value,bound)
    real(dp),intent(in) :: pair(:,:),scale,p,g(:,:),pabs,gabs(:,:)
    integer,intent(in) :: rows(:),cols(:),newrow,newcol
    real(dp),intent(out) :: value,bound
    real(dp) :: corner,col,row
    integer :: i,j
    corner=pair(newrow,newcol)/scale
    value=corner*p;bound=abs(corner)*pabs
    do j=1,size(cols)
      row=pair(newrow,cols(j))/scale
      do i=1,size(rows)
        col=pair(rows(i),newcol)/scale
        value=value+col*row*g(i,j)
        bound=bound+abs(col*row)*gabs(i,j)
      end do
    end do
  end subroutine

  subroutine build_exchange_cache(model,pair,spin,logamp,phase,cache)
    type(square_model_t),intent(in) :: model
    real(dp),intent(in) :: pair(:,:),logamp,phase
    integer,intent(in) :: spin(:)
    type(exchange_cache_t),intent(out) :: cache
    integer :: colors(MAX_SITE),ua(MAX_BLOCK),ub(MAX_BLOCK),da(MAX_BLOCK),db(MAX_BLOCK)
    integer :: upos(MAX_SITE),dpos(MAX_SITE),n,nx,ny,i,j,k,l,vx,vy,kind,iu,id
    real(dp) :: a(MAX_BLOCK,MAX_BLOCK),b(MAX_BLOCK,MAX_BLOCK)
    real(dp) :: ga(MAX_BLOCK,MAX_BLOCK),gb(MAX_BLOCK,MAX_BLOCK)
    real(dp) :: gaa(MAX_BLOCK,MAX_BLOCK),gba(MAX_BLOCK,MAX_BLOCK)
    real(dp) :: pa,pb,paa,pba,scale,v,w,vb,wb,entry,smallest,logscale,base,basebound
    logical :: support
    cache%attempted=.true.;cache%valid=.false.
    exchange_cache_builds=exchange_cache_builds+1_i8
    n=model%nsite
    if(n>MAX_SITE.or.mod(n,2)/=0.or.size(spin)/=n)return
    if(size(pair,1)/=n.or.size(pair,2)/=n.or.count(spin==1)/=n/2)return
    if(abs(phase)/=1._dp.or..not.ieee_is_finite(logamp))return
    if(.not.all(ieee_is_finite(pair)))return
    ! Test all three physical sublattice conventions using exact stored zeros.
    support=.false.
    do kind=1,3
      vx=1;vy=1
      if(kind==2)vy=0
      if(kind==3)vx=0
      colors(1:n)=modulo(vx*model%x+vy*model%y,2)
      if(count(colors(1:n)==0)/=n/2)cycle
      support=.true.
      do j=1,n
        do i=1,n
          if(colors(i)==colors(j).and.pair(i,j)/=0._dp)support=.false.
        end do
      end do
      if(support)exit
    end do
    if(.not.support)return
    nx=count(spin==1.and.colors(1:n)==0);ny=n/2-nx
    if(max(nx,ny)>MAX_BLOCK)return
    scale=maxval(abs(pair));if(scale<=0._dp)return
    smallest=minval(abs(pair),mask=pair/=0._dp)/scale
    if(smallest<=0._dp)return
    ! Exclude dynamic ranges where a positive bound might underflow to zero.
    if(real(n/2,dp)*log(smallest)<-600._dp)return
    upos=0;dpos=0;k=0;l=0;iu=0;id=0
    do i=1,n
      if(colors(i)==0)then
        if(spin(i)==1)then
          k=k+1;ua(k)=i;upos(i)=k
        else
          id=id+1;da(id)=i;dpos(i)=id
        end if
      else
        if(spin(i)==1)then
          l=l+1;ub(l)=i;upos(i)=l
        else
          iu=iu+1;db(iu)=i;dpos(i)=iu
        end if
      end if
    end do
    do j=1,nx
      do i=1,nx
        a(i,j)=pair(ua(i),db(j))/scale
      end do
    end do
    do j=1,ny
      do i=1,ny
        b(i,j)=pair(ub(i),da(j))/scale
      end do
    end do
    call first_minors(a(:nx,:nx),pa,ga(:nx,:nx),paa,gaa(:nx,:nx))
    call first_minors(b(:ny,:ny),pb,gb(:ny,:ny),pba,gba(:ny,:ny))
    if(.not.stable(pa,paa).or..not.stable(pb,pba))return
    base=pa*pb;basebound=paa*pba
    if(.not.stable(base,basebound).or.base==0._dp)return
    logscale=real(n/2,dp)*log(scale)
    if(sign(1._dp,base)/=phase)return
    if(abs(log(abs(base))+logscale-logamp)>1.e-8_dp)return
    cache%phase=0;cache%logamp=-huge(1._dp)
    cache%condition=max(1._dp,basebound/abs(base))
    do j=1,n
      if(spin(j)/=-1)cycle
      do i=1,n
        if(spin(i)/=1)cycle
        iu=upos(i);id=dpos(j)
        if(colors(i)==colors(j))then
          v=0;w=0;vb=0;wb=0
          if(colors(i)==0)then
            do k=1,nx
              entry=pair(j,db(k))/scale
              v=v+entry*ga(iu,k);vb=vb+abs(entry)*gaa(iu,k)
            end do
            do k=1,ny
              entry=pair(ub(k),i)/scale
              w=w+entry*gb(k,id);wb=wb+abs(entry)*gba(k,id)
            end do
          else
            do k=1,ny
              entry=pair(j,da(k))/scale
              v=v+entry*gb(iu,k);vb=vb+abs(entry)*gba(iu,k)
            end do
            do k=1,nx
              entry=pair(ua(k),i)/scale
              w=w+entry*ga(k,id);wb=wb+abs(entry)*gaa(k,id)
            end do
          end if
        else if(colors(i)==0)then
          v=ga(iu,id);vb=gaa(iu,id)
          call bordered(pair,scale,ub(:ny),da(:ny),pb,gb(:ny,:ny),pba,gba(:ny,:ny),j,i,w,wb)
        else
          v=gb(iu,id);vb=gba(iu,id)
          call bordered(pair,scale,ua(:nx),db(:nx),pa,ga(:nx,:nx),paa,gaa(:nx,:nx),j,i,w,wb)
        end if
        if(.not.stable(v,vb).or..not.stable(w,wb))return
        if(v==0._dp.or.w==0._dp)cycle
        cache%condition=max(cache%condition,(vb/abs(v))*(wb/abs(w)))
        if(cache%condition>CONDITION_LIMIT)return
        cache%logamp(i,j)=log(abs(v))+log(abs(w))+logscale
        cache%phase(i,j)=sign(1._dp,v)*sign(1._dp,w)
        cache%logamp(j,i)=cache%logamp(i,j);cache%phase(j,i)=cache%phase(i,j)
      end do
    end do
    cache%valid=.true.;exchange_cache_successes=exchange_cache_successes+1_i8
  end subroutine

  subroutine bipartite_weighted_energy(model,pair,spin,logamp,phase,base_logamp,shift,bond_id,energy,condition,ok)
    type(square_model_t),intent(in) :: model
    real(dp),intent(in) :: pair(:,:),logamp,phase,base_logamp,shift
    integer,intent(in) :: spin(:),bond_id(:)
    real(dp),intent(out) :: energy,condition
    logical,intent(out) :: ok
    type(exchange_cache_t) :: cache
    real(dp) :: diag,off,weight,logterm,drawscale
    integer :: b,k,i,j
    ok=.false.;energy=0;condition=1
    call build_exchange_cache(model,pair,spin,logamp,phase,cache)
    if(.not.cache%valid)return
    weight=exp(max(-700._dp,2*(logamp-base_logamp)-shift));diag=0;off=0
    do b=1,model%nbonds
      i=model%bond_i(b);j=model%bond_j(b)
      diag=diag+.25_dp*model%bond_jex(b)*real(spin(i)*spin(j),dp)
    end do
    do k=1,size(bond_id)
      b=bond_id(k);i=model%bond_i(b);j=model%bond_j(b)
      if(spin(i)==spin(j).or.model%bond_jex(b)==0._dp)cycle
      if(cache%phase(i,j)==0._dp)cycle
      logterm=logamp+cache%logamp(i,j)-2*base_logamp-shift
      off=off+.5_dp*model%bond_jex(b)*phase*cache%phase(i,j)*exp(max(-700._dp,min(700._dp,logterm)))
    end do
    drawscale=real(model%nbonds,dp)/size(bond_id)
    energy=(weight*diag+drawscale*off)/real(model%nsite,dp)
    condition=cache%condition;ok=ieee_is_finite(energy)
  end subroutine
end module
