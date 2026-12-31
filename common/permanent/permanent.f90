module complementary_permanents
  use rvb_model
  implicit none
  private
  public :: spin_kernel, wave, compute_wave, action
  integer,parameter :: m=18,n=2*m,cache_size=4096
  type :: minor
    real(dp) :: value,co(m,m)
  end type
  type :: block
    integer :: size,row(m),col(m)
    real(dp) :: p,c(m,m)
  end type
  type :: spin_kernel
    integer :: shell(m,m),position(n),index(n),nn(4,n)
    real(dp) :: a(m,m)
    integer,allocatable :: sym(:,:,:)
    integer(i8),allocatable :: key(:)
    type(minor),allocatable :: table(:)
    real(dp),allocatable :: fwd(:),adj(:)
  contains
    procedure :: init
    procedure :: set_bonds
    procedure :: solve
    procedure :: differentiate
  end type
  type :: wave
    integer :: spin(n)
    real(dp) :: p,grad(3),exchange(n,n)
  end type
contains
  subroutine init(k,g)
    class(spin_kernel),intent(out) :: k
    type(lattice),intent(in) :: g
    integer :: i,j,x,y,op,u,v,flip,sx,sy,t,xx,yy
    if(g%side/=6) error stop 'Complementary permanents require L=6'
    k%position=[g%a,g%b]
    do i=1,n
      k%index(k%position(i))=i
    end do
    do i=1,n
      t=k%position(i)-1; x=mod(t,6); y=t/6
      k%nn(:,i)=k%index([g%site(x+1,y),g%site(x-1,y),g%site(x,y+1),g%site(x,y-1)])
    end do
    do i=1,m
      do j=1,m
        k%shell(i,j)=g%shell(i,j)
      end do
    end do
    allocate(k%fwd(0:2**m-1),k%adj(0:2**m-1))
    allocate(k%table(cache_size),k%key(cache_size),k%sym(m,2,144)); k%key=-1
    ! Translations preserving the two sublattices, times the eight square symmetries.
    op=0
    do u=0,5
      do v=0,5
        if(mod(u+v,2)/=0) cycle
        do flip=0,1
          do sx=-1,1,2
            do sy=-1,1,2
              op=op+1
              do i=1,n
                t=k%position(i)-1; x=mod(t,6); y=t/6
                xx=merge(x,y,flip==0); yy=merge(y,x,flip==0)
                k%sym(1+mod(i-1,m),1+(i-1)/m,op)=g%sub(g%site(u+sx*xx,v+sy*yy))
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine

  subroutine set_bonds(k,a)
    class(spin_kernel),intent(inout) :: k
    real(dp),intent(in) :: a(:)
    integer :: j
    do j=1,m
      k%a(:,j)=a(k%shell(:,j))
    end do
    k%key=-1
  end subroutine

  ! Forward subset recurrence and its adjoint. The derivative of the
  ! permanent with respect to one entry is its unsigned cofactor.
  subroutine differentiate(k,r,s,b)
    class(spin_kernel),intent(inout) :: k
    integer,intent(in) :: r,s
    type(minor),intent(out) :: b
    real(dp) :: w(m,m),v
    integer :: i,j,t,q,sub,last,rows(m),cols(m),h
    h=popcnt(r); last=2**h-1
    rows(:h)=pack([(i,i=1,m)],[(btest(r,i-1),i=1,m)])
    cols(:h)=pack([(i,i=1,m)],[(btest(s,i-1),i=1,m)])
    w(:h,:h)=k%a(rows(:h),cols(:h))
    k%fwd(0)=1
    do t=1,last
      i=popcnt(t); q=t; v=0
      do while(q/=0)
        j=trailz(q)+1
        v=v+w(i,j)*k%fwd(ibclr(t,j-1))
        q=iand(q,q-1)
      end do
      k%fwd(t)=v
    end do
    b%value=k%fwd(last); b%co(:h,:h)=0
    k%adj(0:last-1)=0; k%adj(last)=1
    do t=last,1,-1
      i=popcnt(t); q=t; v=k%adj(t)
      do while(q/=0)
        j=trailz(q)+1; sub=ibclr(t,j-1)
        b%co(i,j)=b%co(i,j)+v*k%fwd(sub)
        k%adj(sub)=k%adj(sub)+v*w(i,j)
        q=iand(q,q-1)
      end do
    end do
  end subroutine

  subroutine solve(k,spin,sgn,b)
    class(spin_kernel),intent(inout) :: k
    integer,intent(in) :: spin(n),sgn
    type(block),intent(out) :: b
    integer :: i,j,h,op,best,r,s,rr,ss,slot,ri(m),cj(m)
    integer(i8) :: key
    type(minor) :: work
    h=count(spin(:m)==sgn); b%size=h
    if(count(spin(m+1:)==-sgn)/=h) error stop 'Expected zero total magnetization'
    b%row(:h)=pack([(i,i=1,m)],spin(:m)==sgn)
    b%col(:h)=pack([(i,i=1,m)],spin(m+1:)==-sgn)
    r=0; s=0; best=0
    do i=1,h
      r=ibset(r,b%row(i)-1); s=ibset(s,b%col(i)-1)
      ri(i)=i; cj(i)=i
    end do
    if(h>=13) then
      do op=1,144
        rr=0; ss=0
        do i=1,h
          rr=ibset(rr,k%sym(b%row(i),1,op)-1)
          ss=ibset(ss,k%sym(b%col(i),2,op)-1)
        end do
        if(rr<r.or.(rr==r.and.ss<s)) then
          r=rr; s=ss; best=op
        end if
      end do
      if(best/=0) then
        do i=1,h
          ri(i)=popcnt(ibits(r,0,k%sym(b%row(i),1,best)))
          cj(i)=popcnt(ibits(s,0,k%sym(b%col(i),2,best)))
        end do
      end if
      key=ishft(int(r,i8),m)+s
      slot=1+int(mod(ieor(key,shiftr(key,15))+int(r,i8)*31, int(cache_size,i8)))
      if(k%key(slot)/=key) then
        call k%differentiate(r,s,work)
        k%table(slot)=work; k%key(slot)=key
      else
        work=k%table(slot)
      end if
    else
      call k%differentiate(r,s,work)
    end if
    b%p=work%value
    do j=1,h
      do i=1,h
        b%c(b%row(i),b%col(j))=work%co(ri(i),cj(j))
      end do
    end do
  end subroutine

  ! I = A-up, J = B-down. In the Marshall gauge the wave function is
  ! per(a[I,J]) per(a[complement I,complement J]).
  subroutine compute_wave(k,spin,w)
    type(spin_kernel),intent(inout) :: k
    integer,intent(in) :: spin(n)
    type(wave),intent(out) :: w
    type(block) :: b(2)
    integer :: t,i,j,r,c,l,d,idx,a1,a2,b1,b2
    real(dp) :: aug,tmp
    call k%solve(spin,1,b(1)); call k%solve(spin,-1,b(2))
    w%spin=spin; w%p=b(1)%p*b(2)%p
    w%grad=0; w%exchange=0
    do t=1,2
      associate(u=>b(t),v=>b(3-t))
        do i=1,u%size
          r=u%row(i); c=u%col(i)
          do j=1,v%size
            l=v%row(j); d=v%col(j)
            associate(rows=>u%row(:u%size),cols=>u%col(:u%size))
              w%exchange(r,l)=dot_product(u%c(r,cols),k%a(l,cols))
              w%exchange(c+m,d+m)=dot_product(u%c(rows,c),k%a(rows,d))
            end associate
          end do
          do j=1,u%size
            d=u%col(j); idx=k%shell(r,d)-1
            if(idx>0) w%grad(idx)=w%grad(idx)+u%c(r,d)*v%p
          end do
        end do
        ! An A-B exchange moves one row and column to the other block,
        ! and reverses the Marshall gauge sign.
        do i=1,v%size
          r=v%row(i)
          do j=1,v%size
            c=v%col(j); aug=k%a(r,c)*u%p
            do l=1,u%size
              d=u%row(l)
              aug=aug+k%a(d,c)*w%exchange(d,r)
            end do
            w%exchange(r,c+m)=-v%c(r,c)*aug
            w%exchange(c+m,r)=w%exchange(r,c+m)
          end do
        end do
      end associate
    end do
    do i=1,b(1)%size
      do j=1,b(2)%size
        a1=b(1)%row(i); a2=b(2)%row(j); b1=m+b(1)%col(i); b2=m+b(2)%col(j)
        tmp=w%exchange(a1,a2)*w%exchange(a2,a1)
        w%exchange(a1,a2)=tmp; w%exchange(a2,a1)=tmp
        tmp=w%exchange(b1,b2)*w%exchange(b2,b1)
        w%exchange(b1,b2)=tmp; w%exchange(b2,b1)=tmp
      end do
    end do
  end subroutine

  real(dp) function action(k,g,w,j2,j3)
    type(spin_kernel),intent(in) :: k
    type(lattice),intent(in) :: g
    type(wave),intent(in) :: w
    real(dp),intent(in) :: j2,j3
    integer :: i,j,q,sz
    real(dp) :: diag,off,jj(6)
    jj=[1._dp,1._dp,j2,j2,j3,j3]; diag=0; off=0
    do i=1,n
      do q=1,6
        j=k%index(g%edge(q,k%position(i)))
        sz=w%spin(i)*w%spin(j)
        diag=diag+sz*jj(q)
        if(sz<0) off=off+jj(q)*w%exchange(i,j)
      end do
    end do
    action=(.25_dp*diag*w%p+.5_dp*off)/n
  end function
end module
