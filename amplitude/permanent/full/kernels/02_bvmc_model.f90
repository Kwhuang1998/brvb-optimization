module bvmc_model_mod
  use bvmc_precision, only : dp, PI
  use bvmc_config_mod, only : NBOND
  implicit none
  private

  integer, parameter :: DX(NBOND)=[1,0,1,1,2,0]
  integer, parameter :: DY(NBOND)=[0,1,1,-1,0,2]

  type, public :: square_model_t
    integer :: lx=0, ly=0, nsite=0, nbonds=0
    integer, allocatable :: x(:), y(:)
    integer, allocatable :: bond_i(:), bond_j(:), bond_kind(:)
    real(dp), allocatable :: bond_jex(:)
  end type square_model_t

  public :: initialize_square_model, site_index, staggered_m2, axial_m2

contains

  pure integer function site_index(lx,ly,x,y) result(site)
    integer, intent(in) :: lx,ly,x,y
    site=1+modulo(x,lx)+lx*modulo(y,ly)
  end function site_index

  subroutine initialize_square_model(model,lx,ly,j2,j3)
    type(square_model_t), intent(out) :: model
    integer, intent(in) :: lx,ly
    real(dp), intent(in) :: j2,j3
    real(dp) :: shell_j(NBOND)
    integer :: x,y,site,d,b
    model%lx=lx; model%ly=ly; model%nsite=lx*ly
    model%nbonds=NBOND*model%nsite
    allocate(model%x(model%nsite),model%y(model%nsite))
    allocate(model%bond_i(model%nbonds),model%bond_j(model%nbonds))
    allocate(model%bond_kind(model%nbonds),model%bond_jex(model%nbonds))
    shell_j=[1.0_dp,1.0_dp,j2,j2,j3,j3]
    b=0
    do y=0,ly-1
      do x=0,lx-1
        site=site_index(lx,ly,x,y)
        model%x(site)=x; model%y(site)=y
        do d=1,NBOND
          b=b+1
          model%bond_i(b)=site
          model%bond_j(b)=site_index(lx,ly,x+DX(d),y+DY(d))
          model%bond_kind(b)=d
          model%bond_jex(b)=shell_j(d)
        end do
      end do
    end do
  end subroutine initialize_square_model

  pure real(dp) function staggered_m2(model,spin) result(value)
    type(square_model_t), intent(in) :: model
    integer, intent(in) :: spin(:)
    real(dp) :: mz
    integer :: i
    mz=0.0_dp
    do i=1,model%nsite
      mz=mz+0.5_dp*real(spin(i),dp)*merge(1.0_dp,-1.0_dp, &
           modulo(model%x(i)+model%y(i),2)==0)
    end do
    value=3.0_dp*mz*mz/real(model%nsite*model%nsite,dp)
  end function staggered_m2

  pure real(dp) function axial_m2(model,spin,q_pi) result(value)
    type(square_model_t), intent(in) :: model
    integer, intent(in) :: spin(:)
    real(dp), intent(in) :: q_pi
    complex(dp) :: mz
    real(dp) :: phase
    integer :: i
    mz=(0.0_dp,0.0_dp)
    do i=1,model%nsite
      phase=PI*(q_pi*real(model%x(i),dp)+real(model%y(i),dp))
      mz=mz+0.5_dp*real(spin(i),dp)*cmplx(cos(phase),sin(phase),kind=dp)
    end do
    value=3.0_dp*abs(mz)**2/real(model%nsite*model%nsite,dp)
  end function axial_m2

end module bvmc_model_mod
