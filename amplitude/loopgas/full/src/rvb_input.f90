! File readers, matching initialization, and square-lattice exchange conventions.
module rvb_input
  use iso_fortran_env, only: real64, int64, error_unit, iostat_end, iostat_eor
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: load_amplitudes, initial_cover, get_exchanges, seed_chain, fail
contains

  subroutine fail(message)
    character(*), intent(in) :: message
    write(error_unit,'(a)') 'loopgas: '//trim(message)
    error stop 1
  end subroutine

  subroutine open_input(path, u)
    character(*), intent(in) :: path
    integer, intent(out) :: u
    integer :: ios
    character(256) :: msg
    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios,iomsg=msg)
    if (ios/=0) call fail(trim(path)//': '//trim(msg))
  end subroutine

  ! Return the next nonempty line, stripping both common comment characters.
  ! Nonadvancing reads allow full dense matrices without a fixed line length.
  logical function next_line(u, line)
    integer, intent(in) :: u
    character(:), allocatable, intent(out) :: line
    character(512) :: chunk
    integer :: ios, nread, sep
    next_line=.false.
    do
      line=''
      do
        read(u,'(a)',advance='no',iostat=ios,size=nread) chunk
        if (nread>0) line=line//chunk(:nread)
        if (ios/=0) exit
      end do
      if (ios/=iostat_end .and. ios/=iostat_eor) call fail('error reading data file')
      sep=scan(line,'#!')
      if (sep>0) line=line(:sep-1)
      if (len_trim(line)>0) then
        next_line=.true.
        return
      end if
      if (ios==iostat_end) return
    end do
  end function

  subroutine load_amplitudes(path, form, a)
    character(*), intent(in) :: path, form
    real(real64), intent(out) :: a(:,:)
    logical, allocatable :: seen(:,:)
    real(real64) :: val, scale
    real(real64), parameter :: tol=1.e-12_real64
    character(:), allocatable :: line
    integer :: n, i, j, u, ios
    n=size(a,1)
    call open_input(path,u)
    a=0
    select case(trim(form))
    case ('sparse')
      allocate(seen(n,n),source=.false.)
      do while (next_line(u,line))
        read(line,*,iostat=ios) i,j,val
        if (ios/=0) call fail('amplitude rows must contain i j a_ij')
        if (min(i,j)<1 .or. max(i,j)>n) call fail('amplitude site index out of range')
        if (.not.ieee_is_finite(val)) call fail('nonfinite amplitude')
        if (i==j .and. val/=0) call fail('an on-site singlet amplitude must vanish')
        if (seen(i,j)) then
          if (abs(a(i,j)-val)>tol*max(abs(a(i,j)),abs(val))) call fail('conflicting duplicate amplitude')
          cycle
        end if
        a(i,j)=val
        a(j,i)=-val
        seen(i,j)=.true.
        seen(j,i)=.true.
      end do
    case ('dense')
      do i=1,n
        if (.not.next_line(u,line)) call fail('dense amplitude matrix has too few rows')
        read(line,*,iostat=ios) a(i,:)
        if (ios/=0) call fail('dense amplitude row must have N entries')
      end do
      if (next_line(u,line)) call fail('dense amplitude matrix has too many rows')
      if (.not.all(ieee_is_finite(a))) call fail('nonfinite amplitude')
      do i=1,n
        if (a(i,i)/=0) call fail('matrix diagonal must vanish')
        do j=i+1,n
          scale=max(abs(a(i,j)),abs(a(j,i)))
          if (abs(a(i,j)+a(j,i))>tol*scale) call fail('dense amplitude matrix must be antisymmetric')
          ! Work in the convention of the upper triangle after consistency checks.
          a(j,i)=-a(i,j)
        end do
      end do
    case default
      call fail("amplitude_format must be 'sparse' or 'dense'")
    end select
    close(u)
  end subroutine

  subroutine initial_cover(path, a, partner)
    character(*), intent(in) :: path
    real(real64), intent(in) :: a(:,:)
    integer, intent(out) :: partner(:)
    integer :: i,j,u,ios,n
    character(:), allocatable :: line
    n=size(partner)
    partner=0
    if (len_trim(path)==0) then
      call find_matching(a,partner)
      return
    end if
    call open_input(path,u)
    do while(next_line(u,line))
      read(line,*,iostat=ios) i,j
      if (ios/=0) call fail('cover rows must contain i j')
      if (min(i,j)<1 .or. max(i,j)>n) call fail('cover index out of range')
      if (i==j .or. a(i,j)==0) call fail('initial cover contains a forbidden bond')
      if (partner(i)/=0 .or. partner(j)/=0) call fail('site appears twice in initial cover')
      partner(i)=j
      partner(j)=i
    end do
    close(u)
    if (any(partner==0)) call fail('initial cover omits a site')
  end subroutine

  ! Edmonds' unweighted blossom search. It is used once, solely to find
  ! a nonzero starting cover in a graph that can contain odd cycles.
  subroutine find_matching(a, mate)
    real(real64), intent(in) :: a(:,:)
    integer, intent(inout) :: mate(:)
    integer :: n, root, v, w, b, i, vertex, next, head, tail
    integer, allocatable :: base(:), parent(:), queue(:)
    logical, allocatable :: seen(:), flower(:)
    logical :: closes_blossom, augmented
    n=size(mate)
    allocate(base(n),parent(n),queue(n),seen(n),flower(n))
    do root=1,n
      if (mate(root)/=0) cycle
      base=[(i,i=1,n)]
      parent=0
      seen=.false.
      seen(root)=.true.
      head=1
      tail=1
      queue(1)=root
      augmented=.false.
      do while(head<=tail .and. .not.augmented)
        v=queue(head)
        head=head+1
        do w=1,n
          if (a(v,w)==0 .or. base(v)==base(w) .or. mate(v)==w) cycle
          closes_blossom=(w==root)
          if (mate(w)/=0) closes_blossom=closes_blossom .or. parent(mate(w))/=0
          if (closes_blossom) then
            b=ancestor(v,w)
            flower=.false.
            call mark_path(v,b,w)
            call mark_path(w,b,v)
            do i=1,n
              if (.not.flower(base(i))) cycle
              base(i)=b
              if (.not.seen(i)) then
                tail=tail+1
                queue(tail)=i
                seen(i)=.true.
              end if
            end do
          else if (parent(w)==0) then
            parent(w)=v
            if (mate(w)==0) then
              vertex=w
              do while(vertex/=0)
                i=parent(vertex)
                next=mate(i)
                mate(vertex)=i
                mate(i)=vertex
                vertex=next
              end do
              augmented=.true.
              exit
            end if
            i=mate(w)
            if (.not.seen(i)) then
              seen(i)=.true.
              tail=tail+1
              queue(tail)=i
            end if
          end if
        end do
      end do
    end do
    if (any(mate==0)) call fail('nonzero amplitude graph has no perfect matching')
  contains
    integer function ancestor(left,right) result(common)
      integer,intent(in) :: left,right
      logical :: path(n)
      integer :: x
      path=.false.
      x=left
      do
        x=base(x)
        path(x)=.true.
        if (mate(x)==0) exit
        x=parent(mate(x))
      end do
      x=right
      do
        x=base(x)
        if (path(x)) exit
        x=parent(mate(x))
      end do
      common=x
    end function
    subroutine mark_path(start, common, child)
      integer, intent(in) :: start,common,child
      integer :: x,c
      x=start
      c=child
      do while(base(x)/=common)
        flower(base(x))=.true.
        flower(base(mate(x)))=.true.
        parent(x)=c
        c=mate(x)
        x=parent(mate(x))
      end do
    end subroutine
  end subroutine

  subroutine get_exchanges(path,lx,ly,j1x,j1y,j2,j3,ei,ej,coupling)
    character(*), intent(in) :: path
    integer, intent(in) :: lx,ly
    real(real64), intent(in) :: j1x,j1y,j2,j3
    integer, allocatable, intent(out) :: ei(:),ej(:)
    real(real64), allocatable, intent(out) :: coupling(:)
    integer :: n, i,j,dx(6),dy(6), k,x,y,edges,u,ios
    real(real64) :: val, js(6)
    real(real64), allocatable :: matrix(:,:)
    logical, allocatable :: seen(:,:)
    character(:), allocatable :: line
    n=lx*ly
    allocate(matrix(n,n),source=0.0_real64)
    if(len_trim(path)>0) then
      allocate(seen(n,n),source=.false.)
      call open_input(path,u)
      do while(next_line(u,line))
        read(line,*,iostat=ios) i,j,val
        if(ios/=0) call fail('exchange rows must contain i j J_ij')
        if(min(i,j)<1 .or. max(i,j)>n) call fail('exchange index out of range')
        if(i==j .or. .not.ieee_is_finite(val)) call fail('invalid exchange bond')
        if(seen(i,j)) call fail('repeated unordered exchange bond')
        seen(i,j)=.true.
        seen(j,i)=.true.
        matrix(min(i,j),max(i,j))=val
      end do
      close(u)
    else
      dx=[1,0,1,1,2,0]
      dy=[0,1,1,-1,0,2]
      js=[j1x,j1y,j2,j2,j3,j3]
      if(.not.all(ieee_is_finite(js))) call fail('nonfinite J')
      do y=0,ly-1
        do x=0,lx-1
          i=1+x+lx*y
          do k=1,6
            if(js(k)==0) cycle
            j=1+modulo(x+dx(k),lx)+lx*modulo(y+dy(k),ly)
            if(i==j) call fail('periodic displacement gives a self bond; use a custom exchange_file')
            matrix(min(i,j),max(i,j))=matrix(min(i,j),max(i,j))+js(k)
          end do
        end do
      end do
    end if
    edges=count(matrix/=0)
    allocate(ei(edges),ej(edges),coupling(edges))
    k=0
    do i=1,n
      do j=i+1,n
        if(matrix(i,j)==0) cycle
        k=k+1
        ei(k)=i
        ej(k)=j
        coupling(k)=matrix(i,j)
      end do
    end do
  end subroutine

  subroutine seed_chain(seed)
    integer, intent(in) :: seed
    integer, allocatable :: values(:)
    integer :: n,i
    integer(int64) :: x
    call random_seed(size=n)
    allocate(values(n))
    x=1_int64+modulo(int(seed,int64),2147483646_int64)
    do i=1,n
      x=modulo(48271_int64*x,2147483647_int64)
      values(i)=int(x)
    end do
    call random_seed(put=values)
  end subroutine
end module
