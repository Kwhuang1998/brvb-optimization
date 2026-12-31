module loop_coverings
  use rvb_model
  use random_stream
  implicit none
  type :: covering
    type(stream) :: rng
    integer,allocatable :: ab(:,:),ba(:,:),color(:),label(:),counts(:),alias(:)
    real(dp),allocatable :: prob(:),guide(:),ratio(:)
    logical :: signed_bonds, odd=.false.
  contains
    procedure :: start
    procedure :: recolor
    procedure :: worm
    procedure :: valid
    procedure :: observe
  end type
contains
  subroutine start(c,g,a,seed)
    class(covering),intent(out) :: c
    type(lattice),intent(in) :: g
    real(dp),intent(in) :: a(:)
    integer(i8),intent(in) :: seed
    integer :: i,j,m,nlo,nhi,lo(g%half),hi(g%half)
    call c%rng%seed(seed)
    m=g%half
    allocate(c%ab(m,2),c%ba(m,2),c%label(g%sites),c%color(g%sites),c%counts(g%shells),c%alias(m))
    c%guide=max(abs(a),1.e-9_dp); c%ratio=a/c%guide
    c%signed_bonds=any(a<0); c%counts=0; c%counts(1)=g%sites
    ! All A sites share an alias table over relative B displacements.
    c%prob=c%guide(g%orbit)*m/sum(c%guide*g%mult)
    nlo=0; nhi=0
    do i=1,m
      c%alias(i)=i
      call enqueue(i)
      j=g%translate(i,1)
      c%ab(i,:)=j; c%ba(j,:)=i
    end do
    do while(nlo>0.and.nhi>0)
      i=lo(nlo); j=hi(nhi); nlo=nlo-1; nhi=nhi-1
      c%alias(i)=j; c%prob(j)=c%prob(j)-(1-c%prob(i))
      call enqueue(j)
    end do
    c%prob(lo(:nlo))=1; c%prob(hi(:nhi))=1
    call c%recolor(g)
  contains
    subroutine enqueue(k)
      integer,intent(in) :: k
      if(c%prob(k)<1) then
        nlo=nlo+1; lo(nlo)=k
      else
        nhi=nhi+1; hi(nhi)=k
      end if
    end subroutine
  end subroutine

  subroutine recolor(c,g)
    class(covering),intent(inout) :: c
    type(lattice),intent(in) :: g
    integer :: a,i,j,hue
    c%label=0
    do a=1,g%half
      if(c%label(g%a(a))>0) cycle
      i=a; hue=int(iand(c%rng%next(),1_i8))
      do
        j=c%ab(i,1)
        c%color(g%a(i))=hue; c%color(g%b(j))=hue
        c%label(g%a(i))=a; c%label(g%b(j))=a
        i=c%ba(j,2)
        if(i==a) exit
      end do
    end do
  end subroutine

  ! With loop colors fixed the worm chooses among bonds joining equal colors.
  ! A sign is tested only after the hole has closed, even during thermalization.
  logical function worm(c,g) result(negative)
    class(covering),intent(inout) :: c
    type(lattice),intent(in) :: g
    integer :: layer,hole,i,j,k,old,new,next
    real(dp) :: v
    layer=1+int(iand(c%rng%next(),1_i8))
    hole=1+int(c%rng%uniform()*g%half); i=c%ba(hole,layer)
    do
      do
        v=c%rng%uniform()*g%half
        k=1+int(v)
        if(v-int(v)>=c%prob(k)) k=c%alias(k)
        j=g%translate(i,k)
        if(c%color(g%a(i))==c%color(g%b(j))) exit
      end do
      old=g%shell(i,c%ab(i,layer)); new=g%shell(i,j)
      c%counts(old)=c%counts(old)-1; c%counts(new)=c%counts(new)+1
      if((c%ratio(old)<0).neqv.(c%ratio(new)<0)) c%odd=.not.c%odd
      next=c%ba(j,layer); c%ab(i,layer)=j; c%ba(j,layer)=i
      if(j==hole) exit
      i=next
    end do
    negative=c%odd.and..not.any(c%counts>0.and.c%ratio==0)
  end function

  logical function valid(c,g)
    class(covering),intent(in) :: c
    type(lattice),intent(in) :: g
    integer :: layer,i,j,k,cnt(g%shells)
    valid=.false.; cnt=0
    do layer=1,2
      do i=1,g%half
        j=c%ab(i,layer)
        if(c%ba(j,layer)/=i.or.c%color(g%a(i))/=c%color(g%b(j))) return
        k=g%shell(i,j); cnt(k)=cnt(k)+1
      end do
    end do
    valid=all(cnt==c%counts).and.(c%odd.eqv.(mod(sum(cnt,mask=c%ratio<0),2)==1))
  end function

  real(dp) function loop_energy(g,label,j2,j3) result(energy)
    type(lattice),intent(in) :: g
    integer,intent(in) :: label(:)
    real(dp),intent(in) :: j2,j3
    integer :: i,k,pairs(6)
    pairs=0
    do i=1,g%sites
      do k=1,6
        if(label(g%edge(k,i))==label(i)) pairs(k)=pairs(k)+1
      end do
    end do
    energy=(.75_dp/g%sites)*(-sum(pairs(1:2))+j2*sum(pairs(3:4))+j3*sum(pairs(5:6)))
  end function

  subroutine observe(c,g,j2,j3,u,review)
    class(covering),intent(in) :: c
    type(lattice),intent(in) :: g
    real(dp),intent(in) :: j2,j3
    real(dp),intent(inout) :: u(:)
    logical,intent(in) :: review
    integer :: i,k,n,zero,ns,lengths(g%half)
    real(dp) :: w,en,d
    en=loop_energy(g,c%label,j2,j3)
    ns=g%shells-1; w=1; n=0; zero=0
    do k=2,g%shells
      if(c%counts(k)==0) cycle
      if(c%ratio(k)==0) then
        zero=k; n=n+c%counts(k)
      else if(abs(c%ratio(k))<1) then
        w=w*abs(c%ratio(k))**c%counts(k)
      end if
    end do
    u(1)=u(1)+1
    ! A covering with just one zero bond has a nonzero first derivative.
    if(n>0) then
      if(n==1) then
        d=merge(-w,w,c%odd)/c%guide(zero)
        u(5+zero)=u(5+zero)+d; u(5+ns+zero)=u(5+ns+zero)+en*d
      end if
      return
    end if
    u(2:4)=u(2:4)+[w,w*en,w*w]
    if(review) then
      lengths=0
      do i=1,g%sites
        k=c%label(i); lengths(k)=lengths(k)+1
      end do
      u(6)=u(6)+.75_dp*w*sum(real(lengths,dp)**2)/g%sites
    end if
    ! Divide accumulated bond counts by a_k once per batch.
    do k=2,g%shells
      d=c%counts(k)*w
      u(5+k)=u(5+k)+d; u(5+ns+k)=u(5+ns+k)+en*d
    end do
  end subroutine
end module
