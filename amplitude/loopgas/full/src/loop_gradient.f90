module loop_gradient
  use bvmc_precision, only: dp
  implicit none
  private
  integer, parameter :: limit=8, masks=2**limit
  type, public :: block_layout
    integer :: n, ng
    integer, allocatable :: groups(:), sites(:), first(:), param(:,:)
  end type
  public :: make_layout, block_derivatives, observation, to_matrix, to_vector

contains

  subroutine make_layout(layout,lx,ly,extent)
    type(block_layout),intent(out) :: layout
    integer,intent(in) :: lx,ly,extent
    integer :: i,j,k,g,n,x,y
    n=lx*ly; layout%n=n
    allocate(layout%groups(n),layout%sites(n),layout%param(n,n))
    layout%param=0
    k=0
    do i=1,n
      x=mod(i-1,lx); y=(i-1)/lx
      layout%groups(i)=1+x/extent+(1+(lx-1)/extent)*(y/extent)
      do j=i+1,n
        k=k+1
        layout%param(i,j)=k
        layout%param(j,i)=-k
      end do
    end do
    layout%ng=maxval(layout%groups)
    allocate(layout%first(layout%ng+1))
    k=0
    do g=1,layout%ng
      layout%first(g)=k+1
      do i=1,n
        if(layout%groups(i)/=g) cycle
        k=k+1;layout%sites(k)=i
      end do
    end do
    layout%first(layout%ng+1)=k+1
  end subroutine

  subroutine to_matrix(x,a)
    real(dp),intent(in) :: x(:)
    real(dp),intent(out) :: a(:,:)
    integer :: i,j,k
    k=0
    do i=1,size(a,1)
      a(i,i)=0
      do j=i+1,size(a,1)
        k=k+1;a(i,j)=x(k);a(j,i)=-x(k)
      end do
    end do
  end subroutine

  subroutine to_vector(a,x)
    real(dp),intent(in) :: a(:,:)
    real(dp),intent(out) :: x(:)
    integer :: i,j,k
    k=0
    do i=1,size(a,1)-1
      do j=i+1,size(a,1)
        k=k+1;x(k)=a(i,j)
      end do
    end do
  end subroutine

  ! The positive guide stays fixed in a derivative evaluation. Both the signed
  ! permanent and all its cofactors are divided by the same guide permanent.
  subroutine block_derivatives(n,h,guide,factor,deriv)
    integer,intent(in) :: n
    real(dp),intent(in) :: h(limit,limit),guide(limit,limit)
    real(dp),intent(out) :: factor,deriv(limit,limit)
    real(dp) :: f(0:masks-1),p(0:masks-1),back(0:masks-1)
    real(dp) :: a(limit,limit),b(limit,limit),scale(limit)
    integer :: i,j,mask,full,bits,prev
    if(n==1) then
      deriv(1,1)=1/guide(1,1);factor=h(1,1)*deriv(1,1)
      return
    end if
    do i=1,n
      scale(i)=maxval(guide(i,:n))
      a(i,:n)=h(i,:n)/scale(i)
      b(i,:n)=guide(i,:n)/scale(i)
    end do
    full=2**n-1
    f(0)=1;p(0)=1
    do mask=1,full
      i=popcnt(mask);bits=mask;f(mask)=0;p(mask)=0
      do while(bits/=0)
        j=trailz(bits)+1;prev=ibclr(mask,j-1)
        f(mask)=f(mask)+a(i,j)*f(prev)
        p(mask)=p(mask)+b(i,j)*p(prev)
        bits=ibclr(bits,j-1)
      end do
    end do
    factor=f(full)/p(full)
    back(:full)=0;back(full)=1
    deriv(:n,:n)=0
    do mask=full,1,-1
      i=popcnt(mask);bits=mask
      do while(bits/=0)
        j=trailz(bits)+1;prev=ibclr(mask,j-1)
        deriv(i,j)=deriv(i,j)+back(mask)*f(prev)
        back(prev)=back(prev)+back(mask)*a(i,j)
        bits=ibclr(bits,j-1)
      end do
    end do
    do i=1,n
      deriv(i,:n)=deriv(i,:n)/(p(full)*scale(i))
    end do
  end subroutine

  ! After averaging the assignments within each group, weight is the product
  ! of its factors in both coverings. The product rule below uses no division
  ! by target entries or signed permanents, including when a block has a node.
  subroutine observation(layout,spin,partner,a,guide,weight,dweight)
    type(block_layout),intent(in) :: layout
    integer,intent(in) :: spin(:),partner(:,:)
    real(dp),intent(in) :: a(:,:),guide(:,:)
    real(dp),intent(out) :: weight,dweight(:)
    real(dp) :: factors(layout%n),prefix(0:layout%n),tail,c
    real(dp) :: partial(limit,limit,layout%n),h(limit,limit),b(limit,limit)
    integer :: ids(limit,limit,layout%n),order(layout%n)
    integer :: rows(limit),down(limit),g,k,u,m,layer,idx,i,j,nblocks,t
    nblocks=0
    do g=1,layout%ng
      m=0
      do k=layout%first(g),layout%first(g+1)-1
        u=layout%sites(k)
        if(spin(u)<0) cycle
        m=m+1;rows(m)=u
        if(m==limit) then
          call add_pair_of_blocks()
          m=0
        end if
      end do
      if(m>0) call add_pair_of_blocks()
    end do
    prefix(0)=1
    do t=1,nblocks
      prefix(t)=prefix(t-1)*factors(t)
    end do
    weight=prefix(nblocks);tail=1;dweight=0
    do t=nblocks,1,-1
      c=tail*prefix(t-1);m=order(t)
      do j=1,m
        do i=1,m
          idx=ids(i,j,t)
          dweight(abs(idx))=dweight(abs(idx))+merge(c,-c,idx>0)*partial(i,j,t)
        end do
      end do
      tail=tail*factors(t)
    end do
  contains
    subroutine add_pair_of_blocks()
      do layer=1,2
        nblocks=nblocks+1;order(nblocks)=m
        down(:m)=partner(rows(:m),layer)
        do j=1,m
          do i=1,m
            h(i,j)=a(rows(i),down(j))
            b(i,j)=abs(guide(rows(i),down(j)))
            ids(i,j,nblocks)=layout%param(rows(i),down(j))
          end do
        end do
        call block_derivatives(m,h,b,factors(nblocks),partial(:,:,nblocks))
      end do
    end subroutine
  end subroutine
end module
