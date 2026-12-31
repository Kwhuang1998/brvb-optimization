module bvmc_precision
  use, intrinsic :: iso_fortran_env, only : real64, int64, output_unit, error_unit
  implicit none
  private
  integer, parameter, public :: dp = real64
  integer, parameter, public :: i8 = int64
  integer, parameter, public :: stdout = output_unit
  integer, parameter, public :: stderr = error_unit
  real(dp), parameter, public :: PI = acos(-1.0_dp)
end module bvmc_precision
