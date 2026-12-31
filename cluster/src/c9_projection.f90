! C9 cluster Gutzwiller trace for an SU(2)-invariant, zero-displacement
! Schwinger-boson Gaussian parent.  No dependence on any mean-field module.
!
! Input W = I - V^{-1}, V = [[I+n_up,F],[F^dagger,I+n_down^T]], with
! Nambu ordering (b_up sites 1:nc, b_down^dagger sites 1:nc).
! The Gaussian vacuum factor 1/det(V) cancels from every normalized output.
!
! IMPORTANT SCOPE: this fast trace uses
!   <S_i.S_j>_C = 3 <Sz_i Sz_j>_C
! and therefore requires an SU(2) singlet/invariant parent and a spin-scalar
! cluster projector.  Hermiticity alone does not establish that assumption.
! It is NOT a general anisotropic/Sz-only spin-energy implementation.
!
! All 2^nc configurations are retained; no fixed cluster-Sz restriction and
! no bipartite structural-zero or real-matrix assumption is used.
!
! Gradient convention, deliberately WITHOUT a conjugate on gradW:
!   delta energy = real(sum_ij gradW(i,j) * delta W(i,j)).
! This derivative is that of the displayed SU(2) reduced functional.  Its
! physical energy-gradient interpretation requires variations to remain in
! the SU(2)-invariant Gaussian family.  It is not the derivative of an
! anisotropic continuation away from that family.
!
! Status codes: 0 success; 1 shape/size error; 2 nonfinite input/intermediate;
! 3 W not Hermitian within roundoff tolerance; 4 diagonal permanent has a
! significant imaginary component; 5 nonpositive total projection weight;
! 6 significant negative diagonal density weight.
module c9_projection
  use, intrinsic :: iso_fortran_env, only : real64
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  implicit none
  private
  integer, parameter, public :: c9_dp = real64
  integer, parameter, public :: c9_sites = 9
  integer, parameter, public :: c9_modes = 2*c9_sites
  integer, parameter :: max_sites = c9_sites, max_subsets = 2**max_sites
  real(real64), parameter :: zero = 0.0_real64, one = 1.0_real64
  real(real64), parameter :: three_quarters = 0.75_real64
  public :: c9_trace, su2_cluster_trace, permanent_dp

contains

  subroutine c9_trace(W, weights, corr, Z, energy, gradW, info, need_gradient)
    ! weights(i,j), i<j, are the complete coefficients of S_i.S_j in the
    ! requested cluster energy.  The diagonal/lower triangle is ignored.
    ! corr is symmetric real, with corr(i,i)=3/4.  Z=sum_sigma Per(M_sigma)
    ! is SCALED: the physical projection probability is Z/det(V).
    complex(real64), intent(in) :: W(c9_modes,c9_modes)
    real(real64), intent(in) :: weights(c9_sites,c9_sites)
    real(real64), intent(out) :: corr(c9_sites,c9_sites), Z, energy
    complex(real64), intent(out) :: gradW(c9_modes,c9_modes)
    integer, intent(out) :: info
    logical, intent(in) :: need_gradient

    call su2_cluster_trace(c9_sites, W, weights, corr, Z, energy, &
                           gradW, info, need_gradient)
  end subroutine c9_trace


  subroutine su2_cluster_trace(nc, W, weights, corr, Z, energy, gradW, info, need_gradient)
    ! Generic small-cluster form, 1 <= nc <= 9, also useful for independent
    ! two/four-site validation of the same C9 implementation.
    integer, intent(in) :: nc
    complex(real64), intent(in) :: W(:,:)
    real(real64), intent(in) :: weights(:,:)
    real(real64), intent(out) :: corr(:,:), Z, energy
    complex(real64), intent(out) :: gradW(:,:)
    integer, intent(out) :: info
    logical, intent(in) :: need_gradient
    complex(real64) :: m(max_sites,max_sites), minor(max_sites,max_sites)
    complex(real64) :: per, gZ(2*max_sites,2*max_sites), gH(2*max_sites,2*max_sites)
    complex(real64) :: cgZ(2*max_sites,2*max_sites), cgH(2*max_sites,2*max_sites)
    real(real64) :: raw_corr(max_sites,max_sites), corr_comp(max_sites,max_sites)
    real(real64) :: p, e_sigma, h, cZ, cH, per_scale, max_imag, min_p, w_scale
    real(real64) :: tol, sz_product
    integer :: config, i, j, a, b, label(max_sites), spin(max_sites), nm

    info = 0
    corr = zero
    Z = zero
    energy = zero
    gradW = cmplx(zero,zero,real64)
    if (nc < 1 .or. nc > max_sites) then
      info = 1
      return
    end if
    nm = 2*nc
    if (size(W,1) /= nm .or. size(W,2) /= nm .or. &
        size(weights,1) /= nc .or. size(weights,2) /= nc .or. &
        size(corr,1) /= nc .or. size(corr,2) /= nc .or. &
        size(gradW,1) /= nm .or. size(gradW,2) /= nm) then
      info = 1
      return
    end if
    if (.not. all(ieee_is_finite(real(W,real64))) .or. &
        .not. all(ieee_is_finite(aimag(W))) .or. &
        .not. all(ieee_is_finite(weights))) then
      info = 2
      return
    end if
    w_scale = maxval(abs(W))
    tol = 4096.0_real64*epsilon(one)
    if (maxval(abs(W-transpose(conjg(W)))) > tol*max(one,w_scale)) then
      info = 3
      return
    end if

    gZ = cmplx(zero,zero,real64)
    gH = cmplx(zero,zero,real64)
    cgZ = cmplx(zero,zero,real64)
    cgH = cmplx(zero,zero,real64)
    raw_corr = zero
    corr_comp = zero
    h = zero
    cZ = zero
    cH = zero
    per_scale = zero
    max_imag = zero
    min_p = zero

    do config = 0, 2**nc-1
      ! Simultaneous row/column reordering is harmless for a diagonal
      ! permanent. Site-order labels avoid rebuilding sorted up/down lists.
      do i = 1, nc
        if (btest(config,i-1)) then
          label(i) = i
          spin(i) = 1
        else
          label(i) = nc+i
          spin(i) = -1
        end if
      end do
      do j = 1, nc
        do i = 1, nc
          m(i,j) = W(label(i),label(j))
        end do
      end do
      call permanent_dp(m(1:nc,1:nc), per, minor(1:nc,1:nc), need_gradient)
      if (.not. ieee_is_finite(real(per,real64)) .or. &
          .not. ieee_is_finite(aimag(per))) then
        info = 2
        return
      end if
      p = real(per,real64)
      per_scale = max(per_scale,abs(per))
      max_imag = max(max_imag,abs(aimag(per)))
      min_p = min(min_p,p)
      call add_real(Z,cZ,p)
      e_sigma = zero
      do j = 2, nc
        do i = 1, j-1
          sz_product = three_quarters*real(spin(i)*spin(j),real64)
          call add_real(raw_corr(i,j),corr_comp(i,j),sz_product*p)
          e_sigma = e_sigma + weights(i,j)*sz_product
        end do
      end do
      call add_real(h,cH,e_sigma*p)
      if (need_gradient) then
        do j = 1, nc
          b = label(j)
          do i = 1, nc
            a = label(i)
            ! Holomorphic first minors: no conjugation in either the reverse
            ! differentiation or the final bilinear gradient convention.
            call add_complex(gZ(a,b),cgZ(a,b),minor(i,j))
            call add_complex(gH(a,b),cgH(a,b),e_sigma*minor(i,j))
          end do
        end do
      end if
    end do

    if (.not. ieee_is_finite(Z) .or. .not. ieee_is_finite(h)) then
      info = 2
      return
    end if
    ! These checks do not silently clip complex or negative density entries.
    ! Near the vacuum limit per_scale can be extremely small, so use a
    ! relative scale rather than a unit-sized absolute tolerance.
    if (max_imag > tol*max(per_scale,tiny(one))) then
      info = 4
      return
    end if
    if (min_p < -tol*max(per_scale,tiny(one))) then
      info = 6
      return
    end if
    if (Z <= zero) then
      info = 5
      return
    end if
    energy = h/Z
    do i = 1, nc
      corr(i,i) = three_quarters
    end do
    do j = 2, nc
      do i = 1, j-1
        corr(i,j) = raw_corr(i,j)/Z
        corr(j,i) = corr(i,j)
      end do
    end do
    if (need_gradient) then
      gradW = (gH(1:nm,1:nm)-energy*gZ(1:nm,1:nm))/Z
      if (.not. all(ieee_is_finite(real(gradW,real64))) .or. &
          .not. all(ieee_is_finite(aimag(gradW)))) info = 2
    end if
  end subroutine su2_cluster_trace


  subroutine permanent_dp(a, value, first_minors, need_minors)
    ! Subset forward DP followed by reverse accumulation of ALL first minors.
    ! Works for a general COMPLEX matrix: no Hermitian or bipartite assumption.
    ! first_minors(i,j) = d Per(a)/d a(i,j), an ordinary complex derivative.
    ! Cost O(n*2^n), including the reverse pass, memory O(2^n+n^2).
    ! n=0 returns Per(empty)=1. Callers must restrict n<=9.
    complex(real64), intent(in) :: a(:,:)
    complex(real64), intent(out) :: value, first_minors(:,:)
    logical, intent(in) :: need_minors
    complex(real64) :: forward(0:max_subsets-1), reverse(0:max_subsets-1)
    complex(real64) :: sum_value, correction, term
    integer :: n, mask, previous, row, column, remaining, last

    n = size(a,1)
    first_minors = cmplx(zero,zero,real64)
    if (size(a,2) /= n .or. n > max_sites .or. &
        size(first_minors,1) /= n .or. size(first_minors,2) /= n) then
      ! Public helper has a fixed documented domain; a huge finite sentinel
      ! is preferable to silently returning a physically meaningful zero.
      value = cmplx(huge(one),huge(one),real64)
      return
    end if
    last = 2**n-1
    forward(0:last) = cmplx(zero,zero,real64)
    forward(0) = cmplx(one,zero,real64)
    do mask = 1, last
      row = popcnt(mask)
      remaining = mask
      sum_value = cmplx(zero,zero,real64)
      correction = cmplx(zero,zero,real64)
      do while (remaining /= 0)
        column = trailz(remaining)+1
        previous = ibclr(mask,column-1)
        term = a(row,column)*forward(previous)
        call add_complex(sum_value,correction,term)
        remaining = ibclr(remaining,column-1)
      end do
      forward(mask) = sum_value
    end do
    value = forward(last)
    if (.not. need_minors .or. n == 0) return
    reverse(0:last) = cmplx(zero,zero,real64)
    reverse(last) = cmplx(one,zero,real64)
    do mask = last, 1, -1
      row = popcnt(mask)
      remaining = mask
      do while (remaining /= 0)
        column = trailz(remaining)+1
        previous = ibclr(mask,column-1)
        first_minors(row,column) = first_minors(row,column) + reverse(mask)*forward(previous)
        reverse(previous) = reverse(previous) + reverse(mask)*a(row,column)
        remaining = ibclr(remaining,column-1)
      end do
    end do
  end subroutine permanent_dp


  pure subroutine add_real(total, correction, term)
    real(real64), intent(inout) :: total, correction
    real(real64), intent(in) :: term
    real(real64) :: adjusted, updated
    adjusted = term-correction
    updated = total+adjusted
    correction = (updated-total)-adjusted
    total = updated
  end subroutine add_real


  pure subroutine add_complex(total, correction, term)
    complex(real64), intent(inout) :: total, correction
    complex(real64), intent(in) :: term
    complex(real64) :: adjusted, updated
    adjusted = term-correction
    updated = total+adjusted
    correction = (updated-total)-adjusted
    total = updated
  end subroutine add_complex

end module c9_projection
