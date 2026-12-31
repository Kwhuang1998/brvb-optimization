program kernel_checks
  use rvb_model
  use rvb_lbfgs
  use loop_coverings
  use complementary_permanents
  implicit none
  type(lattice) :: geo
  call geo%init(6)
  call check_model()
  call check_edges()
  call check_permanents()
contains
  subroutine check_model()
    type(state) :: z,plus,minus
    type(optimizer) :: opt
    real(dp) :: x(3),a(3),b(3),err
    integer :: i,j
    err=0
    do i=1,2
      x=merge([.02_dp,.01_dp,.18_dp],[.14_dp,-.006_dp,0._dp],i==1)
      if(.not.build_state(geo,x,.true.,z)) error stop 'Parent rejected'
      if(z%a(1)/=1) error stop 'Normalization'
      if(.not.build_state(geo,z%a(2:),.false.,plus)) error stop 'Shell reconstruction'
      if(any(plus%a/=z%a)) error stop 'Reconstruction failed'
      do j=1,3
        a=x; b=x; a(j)=x(j)+1.e-6_dp
        if(j/=3.or.x(j)>0) b(j)=x(j)-1.e-6_dp
        if(.not.build_state(geo,a,.true.,plus)) error stop 'Upper displacement'
        if(.not.build_state(geo,b,.true.,minus)) error stop 'Lower displacement'
        err=max(err,maxval(abs((plus%a-minus%a)/(a(j)-b(j))-z%da(j,:))))
      end do
    end do
    if(err>1.e-5_dp) error stop 'Parent Jacobian'
    if(build_state(geo,[0._dp,0._dp,-.1_dp],.true.,z)) error stop 'Negative gap accepted'
    x=[.03_dp,.01_dp,0._dp]
    call opt%start(geo,x,.true.)
    call opt%step(geo,x,[.01_dp,.02_dp,.3_dp],0)
    if(x(3)/=0) error stop 'Projected gradient on h=0'
    print '(a,es11.4)','PASS parent derivative error ',err
  end subroutine

  subroutine check_edges()
    integer :: label(36),counts(4),i,j,x,y,d
    real(dp) :: j2,j3,want
    do i=0,35
      label(i+1)=mod(i*i+2*(i/6)+3*mod(i,6),5)
    end do
    counts=0
    do i=0,35
      do j=i+1,35
        if(label(i+1)/=label(j+1)) cycle
        x=abs(mod(i,6)-mod(j,6)); y=abs(i/6-j/6)
        d=min(x,6-x)**2+min(y,6-y)**2
        if(d<=4) counts(d)=counts(d)+1
      end do
    end do
    if(min(counts(2),counts(4))==0) error stop 'Missing test shells'
    do i=0,3
      do j=0,2
        j2=.13_dp*i; j3=.125_dp*j
        want=.75_dp*(-counts(1)+j2*counts(2)+j3*counts(4))/36
        if(abs(want-loop_energy(geo,label,j2,j3))>1.e-13_dp) error stop 'Bond count'
      end do
    end do
    print '(a)','PASS loop estimator on 12 coupling points'
  end subroutine

  ! Independent reference in the original spin basis. Build one signed
  ! 18 by 18 permanent, without factorization, symmetry or cofactor reuse.
  real(dp) function reference(kernel,spin,a) result(v)
    type(spin_kernel),intent(in) :: kernel
    integer,intent(in) :: spin(36)
    real(dp),intent(in) :: a(4)
    real(dp) :: mat(18,18)
    real(dp),allocatable :: acc(:)
    integer :: i,j,r,c,t,sub
    r=0; mat=0
    do i=1,36
      if(spin(i)<0) cycle
      r=r+1; c=0
      do j=1,36
        if(spin(j)>0) cycle
        c=c+1
        if(i<=18.and.j>18) mat(r,c)=a(kernel%shell(i,j-18))
        if(j<=18.and.i>18) mat(r,c)=-a(kernel%shell(j,i-18))
      end do
    end do
    allocate(acc(0:2**18-1)); acc(0)=1
    do t=1,2**18-1
      r=popcnt(t); sub=t; v=0
      do while(sub/=0)
        c=trailz(sub)+1; v=v+mat(r,c)*acc(ibclr(t,c-1)); sub=iand(sub,sub-1)
      end do
      acc(t)=v
    end do
    v=v*(-1)**count(spin(:18)==1)
  end function

  subroutine check_permanents()
    integer,parameter :: sizes(*)=[0,3,5,8,9,13,16,18]
    type(spin_kernel) :: k
    type(wave) :: psi,sw
    type(state) :: z
    type(stream) :: rng
    integer :: sample,ii,i,j,spin(36),t(36),swaps
    real(dp) :: a(4),p(4),m(4),err(3),val
    call k%init(geo); call rng%seed(913_i8)
    if(.not.build_state(geo,[.14156402877694246_dp,-.0068736375545553063_dp,0._dp],.true.,z)) error stop 'Seed'
    if(abs(z%a(2)-.056408037699348788_dp)>1.e-13_dp) error stop 'Wrong seed'
    err=0; swaps=0
    do sample=1,3
      if(sample==1) a=z%a
      if(sample==2) a=[1._dp,-.049_dp,.008_dp,.031_dp]
      if(sample==3) a=[1._dp,0._dp,.084_dp,.033_dp]
      call k%set_bonds(a)
      do ii=1,size(sizes)
        spin(:18)=-1; spin(19:)=1
        do i=1,sizes(ii)
          do
            j=rng%pick(18)
            if(spin(j)<0) exit
          end do
          spin(j)=1
          do
            j=18+rng%pick(18)
            if(spin(j)>0) exit
          end do
          spin(j)=-1
        end do
        call compute_wave(k,spin,psi)
        val=reference(k,spin,a)
        err(1)=max(err(1),abs(psi%p-val)/(1+abs(val)))
        do i=1,3
          p=a; m=a; p(i+1)=p(i+1)+1.e-6_dp; m(i+1)=m(i+1)-1.e-6_dp
          val=(reference(k,spin,p)-reference(k,spin,m))/2.e-6_dp
          err(2)=max(err(2),abs(val-psi%grad(i))/(1+abs(val)))
        end do
        do i=1,36
          do
            j=rng%pick(36)
            if(spin(i)/=spin(j)) exit
          end do
          t=spin; t(i)=-t(i); t(j)=-t(j)
          call compute_wave(k,t,sw)
          val=sw%p
          if(mod(i,9)==1) val=reference(k,t,a)
          if((i<=18).neqv.(j<=18)) val=-val
          err(3)=max(err(3),abs(val-psi%exchange(i,j))/(1+abs(val)))
          swaps=swaps+1
        end do
      end do
    end do
    print '(a,i0,a,3es13.5)','Exchanges: ',swaps,'  max scaled value, derivative, exchange errors ',err
    if(any(err>[1.e-8_dp,2.e-5_dp,1.e-8_dp]).or..not.all(ieee_is_finite(err))) error stop 'Permanent regression'
  end subroutine
end program
