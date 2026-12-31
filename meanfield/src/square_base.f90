! Shared definitions. All energies are per site, in physical J1 units.
module square_base
  use, intrinsic :: iso_fortran_env, only: real64, int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, parameter :: dp=real64, nv=7, nb=6
  real(dp), parameter :: pi=acos(-1.0_dp), big=1.0e90_dp
  integer, parameter :: dx(nb)=[1,0,1,1,2,0], dy(nb)=[0,1,1,-1,0,2]
  character(len=12), parameter :: names(4)=[character(len=12)::'neel','stripe','axial','diagonal']
  type :: mesh_t
    integer :: L=0, nk=0
    real(dp) :: shift=0
    real(dp), allocatable :: sn(:,:),cs(:,:),kx(:),ky(:)
  end type
  type :: settings_t
    real(dp) :: amp_max=12.0_dp, gtol=1.0e-5_dp, number_tol=1.0e-8_dp
    real(dp) :: rho(6)=[100.0_dp,1000.0_dp,10000.0_dp,0.0_dp,0.0_dp,0.0_dp]
    real(dp) :: sa_t0=0.06_dp, sa_tf=0.0002_dp, sa_step=0.30_dp
    integer :: nr=3, maxiter=250, sa_steps=1200
    logical :: signed_amplitudes=.false., exact_polish=.true.
  end type
  type :: obs_t
    real(dp) :: e=big,number=0,objective=big,penalty=0
    real(dp) :: abar(nb)=0,bbar(nb)=0,lambda=0,edge=0,eta=0
    real(dp) :: gap=0,gap_scaled=0,nsoft=0,kx=0,ky=0,scale=1
    integer :: soft_count=0
  end type
  type :: result_t
    real(dp) :: x(nv)=0, pg=big
    ! Explicit nested default also supports Intel classic ifort 2021.7.
    type(obs_t) :: o=obs_t()
    real(dp) :: penalty_stage_e=big, penalty_stage_n=0, penalty_stage_f=big, penalty_stage_pg=big, rho_final=0
    integer :: status=-1,neval=0,iterations=0,wall=0
  end type
  type :: rng_t
    integer(int64) :: state=1_int64
  end type
contains
  subroutine make_mesh(g,L,shift)
    type(mesh_t),intent(out)::g
    integer,intent(in)::L
    real(dp),intent(in)::shift
    integer::i,j,k
    if(L<8.or.mod(L,2)/=0) error stop 'L must be even and >= 8'
    ! A common shift of 0 or 1/2 preserves inversion, required by this real singlet kernel.
    if(min(abs(shift),abs(shift-0.5_dp))>1.e-12_dp) error stop 'mesh_shift must be 0 or 0.5'
    g%L=L;g%nk=L*L;g%shift=shift
    allocate(g%sn(nb,g%nk),g%cs(nb,g%nk),g%kx(g%nk),g%ky(g%nk))
    k=0
    do j=0,L-1
      do i=0,L-1
        k=k+1;g%kx(k)=2*pi*(i+shift)/L;g%ky(k)=2*pi*(j+shift)/L
        g%sn(:,k)=sin(dx*g%kx(k)+dy*g%ky(k))
        g%cs(:,k)=cos(dx*g%kx(k)+dy*g%ky(k))
      end do
    end do
  end subroutine
  subroutine init_rng(r,seed)
    type(rng_t),intent(out)::r
    integer(int64),intent(in)::seed
    r%state=1_int64+modulo(seed,2147483646_int64)
  end subroutine
  function uniform(r) result(u)
    type(rng_t),intent(inout)::r
    real(dp)::u
    r%state=modulo(48271_int64*r%state,2147483647_int64)
    u=real(r%state,dp)/2147483647.0_dp
  end function
  function gaussian(r) result(z)
    type(rng_t),intent(inout)::r
    real(dp)::z,u,v
    u=uniform(r);v=uniform(r)
    z=sqrt(-2*log(u))*cos(2*pi*v)
  end function
  subroutine bounds(fam,opt,lo,hi,active,exact)
    integer,intent(in)::fam
    type(settings_t),intent(in)::opt
    real(dp),intent(out)::lo(nv),hi(nv)
    logical,intent(out)::active(nv)
    logical,intent(in)::exact
    lo=0;hi=opt%amp_max
    if(opt%signed_amplitudes) lo(1:5)=-opt%amp_max
    lo(6)=0;hi(6)=1;lo(7)=-40;hi(7)=8
    active=.false.
    select case(fam)
    case(1);active([4,5,7])=.true.
    case(2);active([1,3,5,7])=.true.
    case(3,4);active=.true.
    case default;error stop 'family must be 1..4'
    end select
    if(exact) active(7)=.false.
  end subroutine
  subroutine canonical_x(fam,x,opt)
    integer,intent(in)::fam
    real(dp),intent(inout)::x(nv)
    type(settings_t),intent(in)::opt
    real(dp)::lo(nv),hi(nv)
    logical::active(nv)
    call bounds(fam,opt,lo,hi,active,.false.)
    x=max(lo,min(hi,x))
    select case(fam)
    case(1);x(1:3)=0;x(6)=1
    case(2);x(2)=0;x(4)=0;x(6)=0
    end select
  end subroutine
  function classical_q(fam,j2,j3) result(t)
    integer,intent(in)::fam
    real(dp),intent(in)::j2,j3
    real(dp)::t,c
    t=1
    if(fam==2)t=0
    if(fam==3)then
      if(j3>1.e-14_dp)then
        c=(2*j2-1)/(4*j3);t=acos(max(-1.0_dp,min(1.0_dp,c)))/pi
      else
        t=merge(1.0_dp,0.0_dp,j2<=0.5_dp)
      end if
    else if(fam==4)then
      if(j2+2*j3>0.5_dp)t=acos(-1/(2*(j2+2*j3)))/pi
    end if
  end function
  subroutine seed_x(fam,j2,j3,is,r,x,opt)
    integer,intent(in)::fam,is
    real(dp),intent(in)::j2,j3
    type(rng_t),intent(inout)::r
    real(dp),intent(out)::x(nv)
    type(settings_t),intent(in)::opt
    integer::i
    x=[0.5_dp,0.3_dp,0.35_dp,0.35_dp,0.35_dp,classical_q(fam,j2,j3),-10.0_dp]
    if(is>1)then
      do i=1,5
        x(i)=2.0_dp*uniform(r)
      end do
      if(fam>=3)x(6)=(real(mod(is-2,9),dp)+0.5_dp)/9
    end if
    call canonical_x(fam,x,opt)
  end subroutine
  ! A/P and B/F below are TRIAL GENERATOR coefficients, not their expectation values.
  ! Positive-bond order: x,y,x+y,x-y,2x,2y. P1=1 fixes the redundant overall scale.
  subroutine build_ansatz(fam,x,a,b,da,db)
    integer,intent(in)::fam
    real(dp),intent(in)::x(nv)
    real(dp),intent(out)::a(nb),b(nb),da(nb,nv),db(nb,nv)
    real(dp)::q,s,c,sq,cq,p2,p3,f1,f2,f3
    q=pi*x(6);s=sin(q/2);c=cos(q/2);sq=sin(q);cq=cos(q)
    ! Exact endpoint zeros avoid spurious tiny pairing at symmetry endpoints.
    if(x(6)==1)then;s=1;c=0;sq=0;cq=-1;end if
    if(x(6)==0)then;s=0;c=1;sq=0;cq=1;end if
    p2=x(1);p3=x(2);f1=x(3);f2=x(4);f3=x(5)
    a=0;b=0;da=0;db=0
    select case(fam)
    case(1)
      a=[1.0_dp,1.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp]
      b=[0.0_dp,0.0_dp,-f2,f2,-f3,-f3]
      db(:,4)=[0.0_dp,0.0_dp,-1.0_dp,1.0_dp,0.0_dp,0.0_dp]
      db(:,5)=[0.0_dp,0.0_dp,0.0_dp,0.0_dp,-1.0_dp,-1.0_dp]
    case(2)
      a=[1.0_dp,0.0_dp,p2,p2,0.0_dp,0.0_dp]
      b=[0.0_dp,f1,0.0_dp,0.0_dp,-f3,f3]
      da(3:4,1)=1;db(2,3)=1;db(5,5)=-1;db(6,5)=1
    case(3)
      a=[s,1.0_dp,p2*c,-p2*c,p3*sq,0.0_dp]
      b=[f1*c,0.0_dp,-f2*s,f2*s,f3*cq,-f3]
      da(3,1)=c;da(4,1)=-c;da(5,2)=sq
      db(1,3)=c;db(3,4)=-s;db(4,4)=s;db(5,5)=cq;db(6,5)=-1
      da(:,6)=pi*[c/2,0.0_dp,-p2*s/2,p2*s/2,p3*cq,0.0_dp]
      db(:,6)=pi*[-f1*s/2,0.0_dp,-f2*c/2,f2*c/2,-f3*sq,0.0_dp]
    case(4)
      a=[s,s,p2*sq,0.0_dp,p3*sq,p3*sq]
      b=[f1*c,f1*c,f2*cq,f2,f3*cq,f3*cq]
      da(3,1)=sq;da(5:6,2)=sq
      db(1:2,3)=c;db(3,4)=cq;db(4,4)=1;db(5:6,5)=cq
      da(:,6)=pi*[c/2,c/2,p2*cq,0.0_dp,p3*cq,p3*cq]
      db(:,6)=pi*[-f1*s/2,-f1*s/2,-f2*sq,0.0_dp,-f3*sq,-f3*sq]
    end select
  end subroutine
  subroutine projected_gradient(x,g,lo,hi,active,pg)
    real(dp),intent(in)::x(nv),g(nv),lo(nv),hi(nv)
    logical,intent(in)::active(nv)
    real(dp),intent(out)::pg(nv)
    integer::i
    pg=g
    do i=1,nv
      if(.not.active(i))pg(i)=0
      if(x(i)<=lo(i)+1.e-11_dp.and.g(i)>0)pg(i)=0
      if(x(i)>=hi(i)-1.e-11_dp.and.g(i)<0)pg(i)=0
    end do
  end subroutine
  logical function better(a,b)
    type(result_t),intent(in)::a,b
    ! Quality before energy. An unconverged low-energy point must not win against
    ! a converged state merely by violating the number constraint.
    if(a%status==0.and.b%status/=0)then
      better=.true.
    else if(a%status/=0.and.b%status==0)then
      better=.false.
    else
      better=a%o%e<b%o%e
    end if
  end function
end module
