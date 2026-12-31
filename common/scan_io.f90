module scan_io
  use iso_c_binding, only: c_int,c_char,c_null_char
  use rvb_statistics
  implicit none
  type :: scan_config
    integer :: draws=0,burn=0,batches=0,points=0
    integer(i8) :: seed=0
    real(dp) :: tolerance=0,j(2,1000)
    real(dp),allocatable :: x(:)
  end type
  interface
    function make_directory(path,mode) bind(C,name='mkdir') result(rc)
      import c_int,c_char
      character(kind=c_char),intent(in) :: path(*)
      integer(c_int),value :: mode
      integer(c_int) :: rc
    end function
  end interface
contains
  integer function fields(line)
    character(*),intent(in) :: line
    integer :: i
    logical :: word
    fields=0; word=.false.
    do i=1,len_trim(line)
      if(line(i:i)==' '.or.line(i:i)==achar(9).or.line(i:i)==achar(13)) then
        word=.false.
      else
        if(.not.word) fields=fields+1
        word=.true.
      end if
    end do
  end function

  subroutine read_config(path,g,parent,cfg)
    character(*),intent(in) :: path
    type(lattice),intent(in) :: g
    logical,intent(in) :: parent
    type(scan_config),intent(out) :: cfg
    type(state) :: z
    integer :: f,ios,idx,n
    logical :: control
    real(dp),allocatable :: x(:)
    character(32) :: key
    character(:),allocatable :: line
    allocate(character(max(8192,64*g%shells)) :: line)
    open(newunit=f,file=path,status='old',action='read',iostat=ios)
    call require(ios==0,'Cannot open input')
    control=.false.
    do
      read(f,'(a)',iostat=ios) line
      if(is_iostat_end(ios)) exit
      call require(ios==0,'Input read error')
      idx=index(line,'#')
      if(idx>0) line(idx:)=' '
      n=fields(line)
      if(n==0) cycle
      call require(scan(line,',/*!')==0,'Use whitespace-separated input')
      read(line,*,iostat=ios) key
      call require(ios==0,'Invalid input key')
      select case(key)
      case('control')
        call require(.not.control.and.n==6,'Expected a single control line with five values')
        read(line,*,iostat=ios) key,cfg%draws,cfg%burn,cfg%batches,cfg%seed,cfg%tolerance
        call require(ios==0,'Invalid controls')
        control=.true.
      case('point')
        call require(n==3.and.cfg%points<size(cfg%j,2),'Expected up to 1000 points with two couplings each')
        cfg%points=cfg%points+1
        read(line,*,iostat=ios) key,cfg%j(:,cfg%points)
        call require(ios==0,'Invalid exchange couplings')
        call require(all(ieee_is_finite(cfg%j(:,cfg%points))),'Nonfinite exchange')
      case('parent','bonds')
        call require(.not.allocated(cfg%x).and.(.not.parent.or.key=='parent'),'Provide one compatible initial state')
        call require(n==1+merge(3,g%shells-1,key=='parent'),'Initial coordinates do not match lattice')
        allocate(x(n-1))
        read(line,*,iostat=ios) key,x
        call require(ios==0,'Invalid coordinates')
        call require(build_state(g,x,key=='parent',z),'Unstable or invalid initial state')
        if(parent) then
          cfg%x=x
        else
          cfg%x=z%a(2:)
        end if
      case default
        call require(.false.,'Unknown field: '//trim(key))
      end select
    end do
    close(f)
    call require(allocated(cfg%x).and.control.and.cfg%points>0,'Missing control, state, or coupling points')
    call require(cfg%draws>=ranks*8.and.cfg%draws<=100000000.and.cfg%burn>=0.and.cfg%burn<=10000000,'Invalid sample count')
    call require(cfg%batches>0.and.cfg%batches<10000.and.cfg%seed>0.and.cfg%seed<=1000000000,'Invalid batch limit or seed')
    call require(cfg%tolerance>=0.and.ieee_is_finite(cfg%tolerance),'Invalid tolerance')
  end subroutine

  subroutine new_outputs(path,g,parent,loop,trace,summary)
    character(*),intent(in) :: path
    type(lattice),intent(in) :: g
    logical,intent(in) :: parent,loop
    integer,intent(out) :: trace,summary
    integer :: ios
    call require(make_directory(path//c_null_char,493_c_int)==0,'Use a fresh output directory with an existing parent')
    open(newunit=trace,file=path//'/trace.csv',status='new',iostat=ios)
    call require(ios==0,'Cannot create trace')
    open(newunit=summary,file=path//'/scan.csv',status='new',iostat=ios)
    call require(ios==0,'Cannot create summary')
    call header(trace)
    call header(summary)
  contains
    subroutine header(f)
      integer,intent(in) :: f
      integer :: k,t
      character(4),parameter :: tags(2)=['grad','se  ']
      character(:),allocatable :: prefix
      write(f,'(a)',advance='no') 'point,J2,J3,batch,kind,seed,draws,updates,E_site,SE,guide_ratio,weight_ESS,grad_max,excess_2SE,status'
      if(loop) then
        write(f,'(a)',advance='no') ',S_pipi,S_pipi_SE'
      else
        write(f,'(a)',advance='no') ',acceptance,negative_weight,negative_weight_SE,marshall_sign'
      end if
      write(f,'(a)',advance='no') ',w2,w3,h,lambda_P1,F2_P1,F3_P1,gap_L_lambda,kx_index,ky_index'
      do k=1,g%shells
        write(f,'(a,i0,a,i0)',advance='no') ',a_',g%dx(k),'_',g%dy(k)
      end do
      do t=1,2
        prefix=','//trim(tags(t))//'_'
        if(parent) then
          write(f,'(a)',advance='no') prefix//'w2'//prefix//'w3'//prefix//'h'
        else
          do k=2,g%shells
            write(f,'(a,i0,a,i0)',advance='no') prefix,g%dx(k),'_',g%dy(k)
          end do
        end if
      end do
      write(f,'(a)') ''
      flush(f)
    end subroutine
  end subroutine

  subroutine save_batch(f,cfg,ip,batch,review,seed,updates,status,parent,loop,x,z,e)
    integer,intent(in) :: f,ip,batch,updates
    integer(i8),intent(in) :: seed
    type(scan_config),intent(in) :: cfg
    character(*),intent(in) :: status
    logical,intent(in) :: review,parent,loop
    real(dp),intent(in) :: x(:)
    type(state),intent(in) :: z
    type(estimate),intent(in) :: e
    write(f,'(*(g0,:,","))',advance='no') ip,cfg%j(:,ip),batch,trim(merge('independent','train      ',review)), &
      seed,cfg%draws,updates,e%energy,e%error,e%ratio,e%ess,maxval(abs(e%grad)),e%excess(x,parent),trim(status)
    if(loop) then
      if(review) then
        write(f,'(*(:,",",g0))',advance='no') e%diagnostic,e%diagnostic_se
      else
        write(f,'(a)',advance='no') ',,'
      end if
    else
      write(f,'(*(:,",",g0))',advance='no') e%acceptance,e%diagnostic,e%diagnostic_se,1-2*e%diagnostic
    end if
    if(parent) then
      write(f,'(*(:,",",g0))',advance='no') x,z%lambda,z%f2,z%f3,z%gap,z%kx,z%ky
    else
      write(f,'(a)',advance='no') ',,,,,,,,,'
    end if
    write(f,'(*(:,",",g0))') z%a,e%grad,e%se
    flush(f)
  end subroutine
end module
