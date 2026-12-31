! Signed spin-1/2 singlet amplitude-product RVB, in auxiliary-spin/covering space.
! Configurations contain a bra covering, a ket covering, and a compatible Ising
! coloring. Their unsigned weight is the product of all absolute bond amplitudes.
! Marginalizing the Ising coloring restores the loop fugacity 2**number_of_loops.
module rvb_core
  use iso_fortran_env, only: real64
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: loop_state, initialize, advance, measure, configuration

  integer, parameter :: dp = real64, max_block = 8

  type :: loop_state
    private
    integer :: n, num_groups, block_limit
    real(dp), allocatable :: a(:, :)
    integer, allocatable :: partner(:, :), spin(:), loop_id(:), up(:), down(:)
    integer, allocatable :: group_start(:), group_sites(:)
    ! Column u stores the discrete distribution of allowed down partners of up-site u.
    integer, allocatable :: count(:), choice(:, :)
    real(dp), allocatable :: cdf(:, :)
  end type

contains

  subroutine configuration(state, spin, partner)
    type(loop_state), intent(in) :: state
    integer, intent(out) :: spin(:), partner(:,:)
    spin = state%spin
    partner = state%partner
  end subroutine

  subroutine initialize(state, a, cover, spatial_group, block_limit)
    type(loop_state), intent(out) :: state
    real(dp), intent(in) :: a(:, :)
    integer, intent(in) :: cover(:), spatial_group(:)
    integer, optional, intent(in) :: block_limit
    integer :: n, i, j, g, ng, offset, labels(size(cover)), gid(size(cover))
    real(dp) :: scale

    n = size(cover)
    if (n < 2 .or. mod(n, 2) /= 0) error stop 'RVB requires an even number of sites.'
    if (any(shape(a) /= [n, n]) .or. size(spatial_group) /= n) error stop 'Inconsistent RVB dimensions.'
    if (any(.not. ieee_is_finite(a))) error stop 'Non-finite bond amplitude.'
    if (any(spatial_group < 1)) error stop 'Group labels must be positive.'
    state%n = n
    state%block_limit = max_block
    if (present(block_limit)) state%block_limit = block_limit
    if (state%block_limit < 1 .or. state%block_limit > max_block) error stop 'Block limit must be from 1 to 8.'

    allocate(state%a(n, n), state%partner(n, 2), state%spin(n), state%loop_id(n))
    allocate(state%up(n/2), state%down(n/2), state%count(n), state%choice(n/2, n), state%cdf(n/2, n))
    do i = 1, n
      if (a(i, i) /= 0.0_dp) error stop 'Singlet kernel must have a zero diagonal.'
      state%a(i, i) = 0.0_dp
      do j = i + 1, n
        scale = max(abs(a(i, j)), abs(a(j, i)))
        if (scale > 0.0_dp) then
          if (abs(a(i, j)/scale + a(j, i)/scale) > 1.0e-12_dp) error stop 'Singlet kernel must be antisymmetric.'
        end if
        state%a(i, j) = a(i, j)
        state%a(j, i) = -a(i, j)
      end do
    end do
    do i = 1, n
      j = cover(i)
      if (j < 1 .or. j > n .or. j == i) error stop 'Invalid initial covering.'
      if (cover(j) /= i .or. state%a(i, j) == 0.0_dp) error stop 'Initial covering uses a missing or unpaired edge.'
    end do
    state%partner(:, 1) = cover
    state%partner(:, 2) = cover

    ! Group labels may be arbitrary positive integers. Site order within a group is fixed.
    ng = 0
    do i = 1, n
      do g = 1, ng
        if (labels(g) == spatial_group(i)) exit
      end do
      if (g > ng) then
        ng = ng + 1
        labels(ng) = spatial_group(i)
      end if
      gid(i) = g
    end do
    state%num_groups = ng
    allocate(state%group_start(ng + 1), state%group_sites(n))
    offset = 1
    do g = 1, ng
      state%group_start(g) = offset
      do i = 1, n
        if (gid(i) /= g) cycle
        state%group_sites(offset) = i
        offset = offset + 1
      end do
    end do
    state%group_start(ng + 1) = offset
    call color_loops(state)
  end subroutine

  subroutine color_loops(state)
    type(loop_state), intent(inout) :: state
    integer :: start, i, j, label, orientation, k_up, k_down
    real(dp) :: u

    label = 0
    state%loop_id = 0
    do start = 1, state%n
      if (state%loop_id(start) /= 0) cycle
      label = label + 1
      call random_number(u)
      orientation = merge(1, -1, u < 0.5_dp)
      i = start
      do
        j = state%partner(i, 1)
        state%loop_id(i) = label
        state%loop_id(j) = label
        state%spin(i) = orientation
        state%spin(j) = -orientation
        i = state%partner(j, 2)
        if (i == start) exit
      end do
    end do
    k_up = 0
    k_down = 0
    do i = 1, state%n
      if (state%spin(i) > 0) then
        k_up = k_up + 1
        state%up(k_up) = i
      else
        k_down = k_down + 1
        state%down(k_down) = i
      end if
    end do
  end subroutine

  subroutine prepare_partners(state)
    type(loop_state), intent(inout) :: state
    integer :: k, b, i, j, count
    real(dp) :: scale, total, w
    do k = 1, size(state%up)
      i = state%up(k)
      scale = maxval(abs(state%a(state%down, i)))
      if (scale == 0.0_dp) error stop 'Auxiliary up spin has no allowed partner.'
      total = 0.0_dp
      count = 0
      do b = 1, size(state%down)
        j = state%down(b)
        w = abs(state%a(j, i))
        if (w == 0.0_dp) cycle
        count = count + 1
        total = total + w/scale
        state%choice(count, i) = j
        state%cdf(count, i) = total
      end do
      state%count(i) = count
    end do
  end subroutine

  subroutine advance(state, nworms)
    type(loop_state), intent(inout) :: state
    integer, intent(in) :: nworms
    integer :: step, layer, hole, row, col, next_row, lo, hi, mid
    real(dp) :: u, target

    if (nworms < 1) error stop 'nworms must be positive.'
    call prepare_partners(state)
    do step = 1, nworms
      call random_number(u)
      layer = 1 + int(2*u)
      call random_number(u)
      hole = state%down(1 + int(size(state%down)*u))
      row = state%partner(hole, layer)
      ! Move the unpaired up spin, closing upon hitting the original down hole.
      ! Forward and reverse paths visit the same up rows, hence their row
      ! normalizers cancel; the path probability ratio is the covering weight ratio.
      do
        call random_number(u)
        lo = 1
        hi = state%count(row)
        target = u*state%cdf(hi, row)
        do while (lo < hi)
          mid = lo + (hi - lo)/2
          if (target < state%cdf(mid, row)) then
            hi = mid
          else
            lo = mid + 1
          end if
        end do
        col = state%choice(lo, row)
        next_row = state%partner(col, layer)
        state%partner(col, layer) = row
        state%partner(row, layer) = col
        if (col == hole) exit
        row = next_row
      end do
    end do
    call color_loops(state)
  end subroutine

  ! Given R, an up-to-down singlet contributes a(up,down). The two-covering sign
  ! is unchanged if any transition loop is flipped, including on nonbipartite graphs.
  function covering_sign(state) result(s)
    type(loop_state), intent(in) :: state
    real(dp) :: s
    integer :: layer, k, u
    s = 1.0_dp
    do layer = 1, 2
      do k = 1, size(state%up)
        u = state%up(k)
        if (state%a(u, state%partner(u, layer)) < 0.0_dp) s = -s
      end do
    end do
  end function

  subroutine measure(state, mode, i_edge, j_edge, coupling, sign_est, signed_e, raw_sign)
    type(loop_state), intent(in) :: state
    character(len=*), intent(in) :: mode
    integer, intent(in) :: i_edge(:), j_edge(:)
    real(dp), intent(in) :: coupling(:)
    real(dp), intent(out) :: sign_est, signed_e
    real(dp), optional, intent(out) :: raw_sign
    integer :: k, i, j
    real(dp) :: energy

    if (size(i_edge) /= size(coupling) .or. size(j_edge) /= size(coupling)) error stop 'Exchange-list shape mismatch.'
    energy = 0.0_dp
    select case (mode)
    case ('raw')
      sign_est = covering_sign(state)
      if (present(raw_sign)) raw_sign = sign_est
      do k = 1, size(coupling)
        i = i_edge(k)
        j = j_edge(k)
        if (state%loop_id(i) == state%loop_id(j)) energy = energy + coupling(k)*state%spin(i)*state%spin(j)
      end do
    case ('block')
      sign_est = conditioned_sign(state)
      if (present(raw_sign)) raw_sign = covering_sign(state)
      ! This diagonal estimator is fixed by R even as the integrated matchings change.
      ! SU(2) invariance of the singlet state gives <Si.Sj> = 3 <Siz Sjz>.
      do k = 1, size(coupling)
        i = i_edge(k)
        j = j_edge(k)
        energy = energy + coupling(k)*state%spin(i)*state%spin(j)
      end do
    case default
      error stop 'Measurement mode must be raw or block.'
    end select
    signed_e = sign_est*0.75_dp*(energy/state%n)
  end subroutine

  function conditioned_sign(state) result(s)
    type(loop_state), intent(in) :: state
    real(dp) :: s
    integer :: g, k, i, m, rows(max_block)
    s = 1.0_dp
    ! Groups depend on positions and the coloring only. Incoming *down* sites can
    ! be arbitrarily far away. Fix their set in each group, not their assignment.
    do g = 1, state%num_groups
      m = 0
      do k = state%group_start(g), state%group_start(g + 1) - 1
        i = state%group_sites(k)
        if (state%spin(i) < 0) cycle
        m = m + 1
        rows(m) = i
        if (m == state%block_limit) then
          s = s*two_layer_factor(state, rows, m)
          m = 0
        end if
      end do
      if (m > 0) s = s*two_layer_factor(state, rows, m)
    end do
  end function

  function two_layer_factor(state, rows, m) result(factor)
    type(loop_state), intent(in) :: state
    integer, intent(in) :: rows(max_block), m
    real(dp) :: factor, h(max_block, max_block)
    integer :: layer, k, j
    factor = 1.0_dp
    do layer = 1, 2
      do k = 1, m
        j = state%partner(rows(k), layer)
        h(1:m, k) = state%a(rows(1:m), j)
      end do
      factor = factor*permanent_ratio(h, m)
    end do
  end function

  ! Signed permanent divided by the permanent of entrywise absolute values.
  ! Subsets of occupied columns encode all assignments of the first popcnt(mask) rows.
  function permanent_ratio(h, m) result(ratio)
    integer, intent(in) :: m
    real(dp), intent(in) :: h(max_block, max_block)
    real(dp) :: ratio, x(max_block, max_block), signed_sum(0:2**max_block - 1), abs_sum(0:2**max_block - 1)
    integer :: i, j, mask, previous, full, bits
    if (m == 1) then
      ratio = sign(1.0_dp, h(1, 1))
      return
    end if
    do i = 1, m
      x(i, 1:m) = h(i, 1:m)/maxval(abs(h(i, 1:m)))
    end do
    full = 2**m - 1
    signed_sum(0) = 1.0_dp
    abs_sum(0) = 1.0_dp
    do mask = 1, full
      i = popcnt(mask)
      signed_sum(mask) = 0.0_dp
      abs_sum(mask) = 0.0_dp
      bits = mask
      do while (bits > 0)
        j = trailz(bits) + 1
        previous = ibclr(mask, j - 1)
        signed_sum(mask) = signed_sum(mask) + x(i, j)*signed_sum(previous)
        abs_sum(mask) = abs_sum(mask) + abs(x(i, j))*abs_sum(previous)
        bits = ibclr(bits, j - 1)
      end do
    end do
    if (abs_sum(full) > 100.0_dp*tiny(1.0_dp)) then
      ratio = signed_sum(full)/abs_sum(full)
    else
      ! Extreme row dynamic ranges can underflow every complete product.
      ratio = log_permanent_ratio(h, m)
    end if
  end function

  function log_permanent_ratio(h, m) result(ratio)
    integer, intent(in) :: m
    real(dp), intent(in) :: h(max_block, max_block)
    real(dp) :: ratio, log_den(0:2**max_block - 1), rel(0:2**max_block - 1), weighted, den
    real(dp) :: logs(max_block), peak, weight
    logical :: accessible(0:2**max_block - 1), term(max_block)
    integer :: mask, i, j, previous, full
    full = 2**m - 1
    accessible(0) = .true.
    log_den(0) = 0.0_dp
    rel(0) = 1.0_dp
    do mask = 1, full
      i = popcnt(mask)
      term(1:m) = .false.
      peak = -huge(1.0_dp)
      do j = 1, m
        if (.not. btest(mask, j - 1) .or. h(i, j) == 0.0_dp) cycle
        previous = ibclr(mask, j - 1)
        if (.not. accessible(previous)) cycle
        term(j) = .true.
        logs(j) = log(abs(h(i, j))) + log_den(previous)
        peak = max(peak, logs(j))
      end do
      accessible(mask) = any(term(1:m))
      if (.not. accessible(mask)) cycle
      weighted = 0.0_dp
      den = 0.0_dp
      do j = 1, m
        if (.not. term(j)) cycle
        previous = ibclr(mask, j - 1)
        weight = exp(logs(j) - peak)
        den = den + weight
        weighted = weighted + sign(weight, h(i, j))*rel(previous)
      end do
      rel(mask) = weighted/den
      log_den(mask) = peak + log(den)
    end do
    ! The sampled covering itself supplies a nonzero diagonal product.
    if (.not. accessible(full)) error stop 'Conditional block unexpectedly has no supported matching.'
    ratio = rel(full)
  end function

end module rvb_core
