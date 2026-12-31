module bvmc_config_mod
  use bvmc_precision, only : dp, i8
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  implicit none
  private

  integer, parameter, public :: NBOND = 6
  integer, parameter, public :: NSTATE = 3
  integer, parameter, public :: S_QSL = 1
  integer, parameter, public :: S_NEEL = 2
  integer, parameter, public :: S_AXIAL = 3

  type, public :: parent_state_t
    character(len=32) :: label = ''
    real(dp) :: avec(NBOND) = 0.0_dp
    real(dp) :: bvec(NBOND) = 0.0_dp
    real(dp) :: dlambda = 0.0_dp
    real(dp) :: q_pi = 1.0_dp
  end type parent_state_t

  type, public :: bvmc_config_t
    integer :: lx = 6
    integer :: ly = 6
    real(dp) :: j2 = 0.40_dp
    real(dp) :: j3 = 0.20_dp
    type(parent_state_t) :: state(NSTATE)
    integer :: samples_per_rank = 512
    integer :: burn_steps = 512
    integer :: sample_stride = 1
    integer :: bond_samples = 2
    integer :: block_size = 32
    integer(i8) :: base_seed = 2026090301_i8
    integer :: exact_max_sites = 16
    logical :: restart = .true.
    integer :: expected_ranks = 0
    character(len=256) :: output_dir = 'results'
  end type bvmc_config_t

  public :: read_bvmc_config, validate_bvmc_config

contains

  subroutine read_bvmc_config(path, cfg)
    character(len=*), intent(in) :: path
    type(bvmc_config_t), intent(out) :: cfg
    integer :: u, ios
    integer :: lx, ly, samples_per_rank, burn_steps, sample_stride
    integer :: bond_samples, block_size, exact_max_sites, expected_ranks
    integer(i8) :: base_seed
    real(dp) :: j2, j3, dlambda_qsl, dlambda_neel, dlambda_axial
    real(dp) :: q_axial_pi
    real(dp) :: a_qsl(NBOND), b_qsl(NBOND)
    real(dp) :: a_axial(NBOND), b_axial(NBOND)
    logical :: restart
    character(len=256) :: output_dir
    namelist /model/ lx, ly, j2, j3
    namelist /parents/ a_qsl, b_qsl, dlambda_qsl, dlambda_neel, &
         a_axial, b_axial, dlambda_axial, q_axial_pi
    namelist /monte_carlo/ samples_per_rank, burn_steps, sample_stride, &
         bond_samples, block_size, base_seed
    namelist /output/ exact_max_sites, restart, expected_ranks, output_dir

    lx=cfg%lx; ly=cfg%ly; j2=cfg%j2; j3=cfg%j3
    a_qsl=[0.5508180799213251_dp,0.5508180799213251_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp]
    b_qsl=[0.0_dp,0.0_dp,-0.3402572363291215_dp,0.3402572363291215_dp, &
            -0.2477803055830431_dp,-0.2477803055830431_dp]
    dlambda_qsl=1.8822860358089777e-3_dp
    dlambda_neel=1.0e-8_dp
    a_axial=[0.4285921076807018_dp,0.6528845838846105_dp, &
              3.4547128713600736e-6_dp,-3.4547128713600736e-6_dp, &
              8.0249819861651171e-6_dp,0.0_dp]
    b_axial=[4.3058427813908231e-6_dp,0.0_dp,-0.3547220073911303_dp, &
              0.3547220073911303_dp,0.03789850676762695_dp, &
              -0.27438315090917875_dp]
    dlambda_axial=2.7753687531673066e-4_dp
    q_axial_pi=0.45589321018878770_dp
    samples_per_rank=cfg%samples_per_rank; burn_steps=cfg%burn_steps
    sample_stride=cfg%sample_stride; bond_samples=cfg%bond_samples
    block_size=cfg%block_size; base_seed=cfg%base_seed
    exact_max_sites=cfg%exact_max_sites; restart=cfg%restart
    expected_ranks=cfg%expected_ranks; output_dir=cfg%output_dir

    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open bVMC namelist.'
    read(u,nml=model,iostat=ios)
    if (ios/=0) error stop 'Cannot read &model.'
    rewind(u); read(u,nml=parents,iostat=ios)
    if (ios/=0) error stop 'Cannot read &parents.'
    rewind(u); read(u,nml=monte_carlo,iostat=ios)
    if (ios/=0) error stop 'Cannot read &monte_carlo.'
    rewind(u); read(u,nml=output,iostat=ios)
    if (ios/=0) error stop 'Cannot read &output.'
    close(u)

    cfg%lx=lx; cfg%ly=ly; cfg%j2=j2; cfg%j3=j3
    cfg%samples_per_rank=samples_per_rank; cfg%burn_steps=burn_steps
    cfg%sample_stride=sample_stride; cfg%bond_samples=bond_samples
    cfg%block_size=block_size; cfg%base_seed=base_seed
    cfg%exact_max_sites=exact_max_sites; cfg%restart=restart
    cfg%expected_ranks=expected_ranks; cfg%output_dir=trim(output_dir)
    cfg%state(S_QSL)%label='gapped_zero_flux'
    cfg%state(S_QSL)%avec=a_qsl; cfg%state(S_QSL)%bvec=b_qsl
    cfg%state(S_QSL)%dlambda=dlambda_qsl; cfg%state(S_QSL)%q_pi=1.0_dp
    cfg%state(S_NEEL)%label='neel_ordered_limit'
    cfg%state(S_NEEL)%avec=a_qsl; cfg%state(S_NEEL)%bvec=b_qsl
    cfg%state(S_NEEL)%dlambda=dlambda_neel; cfg%state(S_NEEL)%q_pi=1.0_dp
    cfg%state(S_AXIAL)%label='axial_spiral'
    cfg%state(S_AXIAL)%avec=a_axial; cfg%state(S_AXIAL)%bvec=b_axial
    cfg%state(S_AXIAL)%dlambda=dlambda_axial
    cfg%state(S_AXIAL)%q_pi=q_axial_pi
    call validate_bvmc_config(cfg)
  end subroutine read_bvmc_config

  subroutine validate_bvmc_config(cfg)
    type(bvmc_config_t), intent(in) :: cfg
    integer :: s
    if (cfg%lx<4 .or. cfg%ly<4) error stop 'Use Lx,Ly >= 4.'
    if (modulo(cfg%lx*cfg%ly,2)/=0) error stop 'The number of sites must be even.'
    if (cfg%j2<0.0_dp) error stop 'Expected nonnegative J2.'
    if (.not.ieee_is_finite(cfg%j3)) error stop 'Expected finite signed J3.'
    if (cfg%samples_per_rank<cfg%block_size .or. cfg%block_size<2) &
      error stop 'Need at least one block with block_size >= 2.'
    if (modulo(cfg%samples_per_rank,cfg%block_size)/=0) &
      error stop 'samples_per_rank must be divisible by block_size.'
    if (cfg%burn_steps<0 .or. cfg%sample_stride<1 .or. cfg%bond_samples<1) &
      error stop 'Invalid Monte Carlo controls.'
    if (cfg%expected_ranks<0) error stop 'expected_ranks cannot be negative.'
    do s=1,NSTATE
      if (cfg%state(s)%dlambda<=0.0_dp) error stop 'Every parent needs dlambda > 0.'
    end do
  end subroutine validate_bvmc_config

end module bvmc_config_mod
