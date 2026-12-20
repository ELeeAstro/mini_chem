module mini_ch_precision
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  implicit none

  !! Precision kinds, compile this module first
  !! Try another set below if one does not compile

  private
  public :: sp, dp !, qp


  ! Fortran 2008 intrinsic precisions - recommended if possible
  integer, parameter :: sp = REAL32
  integer, parameter :: dp = REAL64
  ! integer, parameter :: qp = REAL128

  ! Selected real kind precisions: selected_real_kind(decimal places, exponent)
  !integer, parameter :: sp = selected_real_kind(6, 37)
  !integer, parameter :: dp = selected_real_kind(15, 307)
  !integer, parameter :: qp = selected_real_kind(33, 4931)

  ! Ensure machine precision for single and double precision
  !integer, parameter :: sp = kind(1.0)
  !integer, parameter :: dp = kind(1.0d0)

  ! Ensure dp and qp are double and quadruple precision
  !integer, parameter ::  sp = kind(1.0)
  !integer, parameter :: dp = selected_real_kind(2*precision(1.0_sp))
  !integer, parameter :: qp = selected_real_kind(2*precision(1.0_dp))


end module mini_ch_precision
