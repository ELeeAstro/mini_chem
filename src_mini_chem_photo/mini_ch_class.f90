module mini_ch_class
  use mini_ch_precision
  implicit none

  type reaction
    integer :: id
    integer :: re_t
    real(dp) :: Tmin, Tmax
    integer :: n_re, n_pr
    real(dp) :: A, B, C
    real(dp) :: A0, B0, C0, Ainf, Binf, Cinf
    real(dp) :: rev_coeff
    character(len=50) :: fname
    character(len=20), allocatable, dimension(:) :: c_re, c_pr
    integer, allocatable, dimension(:) :: stoi_re, stoi_pr
    integer, allocatable, dimension(:) :: gi_re, gi_pr
    real(dp) :: dH, ds, Keq, f, r, net, dmu
    ! Reaction table data
    integer :: nT, nP, nkf
    real(dp), allocatable, dimension(:) :: T, P, lT, lP
    real(dp), allocatable, dimension(:,:) :: kf, lkf

    integer :: br_idx

  end type reaction

  type species
    integer :: id, n_a
    character(len=20) :: c
    real(dp) :: mw, nd
    real(dp), allocatable, dimension(:) :: a_l, a_h

    integer :: nbr, nbr_wl, th_idx
    real(dp) :: thresh
    real(dp), allocatable, dimension(:) :: ph_axsec, ph_ixsec, Ray_xsec
    real(dp), allocatable, dimension(:) :: br_wl
    real(dp), allocatable, dimension(:,:) :: br, ph_dxsec

  end type species

  real(dp), parameter :: pi = 4.0_dp*atan(1.0_dp)
  real(dp), parameter :: kb = 1.380649e-16_dp     ! Boltzmann constant [erg K-1]
  real(dp), parameter :: R = 8.31446261815324e7_dp ! Gas constant [erg mol-1 K-1]
  real(dp), parameter :: c_s = 2.99792458e10_dp
  real(dp), parameter :: h_p = 6.62607015e-27_dp
  real(dp), parameter :: P0 = 1.0e6_dp             ! Standard-state pressure, 1 bar [dyne cm-2]
  real(dp), parameter :: amu = 1.66053906660e-24_dp

  real(dp), parameter :: Rsun = 6.95700e10_dp      ! Solar radius [cm]
  real(dp), parameter :: au = 1.495978707e13_dp    ! Astronomical unit [cm]

  real(dp), parameter :: f_con = 0.001_dp
  real(dp), parameter :: del_con = 0.01_dp
  real(dp), parameter :: eps_con = 1.0e-4_dp

  integer :: n_reac, n_sp
  type(reaction), allocatable, dimension(:) :: re
  type(species), allocatable, dimension(:) :: g_sp

  real(dp), allocatable, dimension(:) :: Keq
  real(dp), allocatable, dimension(:) :: re_f, re_r

  integer :: nwl
  real(dp), allocatable, dimension(:) :: wl_grid, s_flux, wn_grid
  real(dp), allocatable, dimension(:,:) :: a_flux
  !$omp threadprivate(Keq, re_f, re_r)

contains

  subroutine locate(arr, n, var, idx)
    implicit none

    integer, intent(in) :: n
    integer, intent(out) :: idx
    real(dp), dimension(n), intent(in) :: arr
    real(dp),intent(in) ::  var
    integer :: jl, jm, ju

    ! Search an array using bi-section (numerical methods)
    ! Then return array index that is lower than var in arr

    jl = 0
    ju = n+1
    do while (ju-jl > 1)
      jm = (ju+jl)/2
      if ((arr(n) > arr(1)).eqv.(var > arr(jm))) then
        jl=jm
      else
        ju=jm
      end if
    end do

    idx = jl

  end subroutine locate

  subroutine linear_interp(xval, x1, x2, y1, y2, yval)
    implicit none

    real(kind=dp), intent(in) :: xval, y1, y2, x1, x2
    real(kind=dp), intent(out) :: yval
    real(kind=dp) :: norm

    if (x1 >= x2) then
      print*, 'Error in linear_interp: x1 >= x2 - STOPPING', x1, x2
      stop
    end if

    norm = 1.0_dp / (x2 - x1)

    yval = (y1 * (x2 - xval) + y2 * (xval - x1)) * norm

  end subroutine linear_interp

  ! Perform linear interpolation in log10 space
  subroutine linear_log_interp(xval, x1, x2, y1, y2, yval)
    implicit none

    real(dp), intent(in) :: xval, y1, y2, x1, x2
    real(dp) :: lxval, ly1, ly2, lx1, lx2
    real(dp), intent(out) :: yval
    real(dp) :: norm

    ly1 = log10(y1); ly2 = log10(y2)

    norm = 1.0_dp / log10(x2/x1)

    yval = 10.0_dp**((ly1 * log10(x2/xval) + ly2 * log10(xval/x1)) * norm)

  end subroutine linear_log_interp

  subroutine bilinear_interp(xval, yval, x1, x2, y1, y2, a11, a21, a12, a22, aval)
    implicit none

    real(dp), intent(in) :: xval, yval, x1, x2, y1, y2, a11, a21, a12, a22
    real(dp), intent(out) :: aval
    real(dp) :: norm

    norm = 1.0_dp / (x2 - x1) / (y2 - y1)

    aval = a11 * (x2 - xval) * (y2 - yval) * norm &
      & + a21 * (xval - x1) * (y2 - yval) * norm &
      & + a12 * (x2 - xval) * (yval - y1) * norm &
      & + a22 * (xval - x1) * (yval - y1) * norm

  end subroutine bilinear_interp

  subroutine bilinear_log_interp(xval, yval, x1, x2, y1, y2, a11, a21, a12, a22, aval)
    implicit none

    real(dp), intent(in) :: xval, yval, x1, x2, y1, y2, a11, a21, a12, a22
    real(dp), intent(out) :: aval

    real(dp) :: lxval, lyval, lx1, lx2, ly1, ly2, la11, la21, la12, la22
    real(dp) :: norm

    lxval = log10(xval); lyval = log10(yval)
    lx1 = log10(x1);  lx2 = log10(x2)
    ly1 = log10(y1);  ly2 = log10(y2)
    la11 = log10(a11); la21 = log10(a21); la12 = log10(a12); la22 = log10(a22)

    norm = 1.0_dp / (lx2 - lx1) / (ly2 - ly1)

    aval = 10.0**(la11 * (lx2 - lxval) * (ly2 - lyval) * norm &
      & + la21 * (lxval - lx1) * (ly2 - lyval) * norm &
      & + la12 * (lx2 - lxval) * (lyval - ly1) * norm &
      & + la22 * (lxval - lx1) * (lyval - ly1) * norm)

  end subroutine bilinear_log_interp

  ! Choose the PCHIP stencil around the interval containing xv.
  ! Interval [x(i), x(i+1)] is used with up to one extra node on each side:
  ! the stencil is x(lo:lo+ns-1) and the interval is node j to node j+1 in it.
  subroutine pchip_stencil(x, n, xv, lo, ns, j)
    implicit none

    integer, intent(in) :: n
    real(dp), dimension(n), intent(in) :: x
    real(dp), intent(in) :: xv
    integer, intent(out) :: lo, ns, j

    integer :: i, hi

    if (n == 1) then
      lo = 1
      ns = 1
      j = 1
      return
    end if

    call locate(x, n, xv, i)
    i = min(max(i, 1), n - 1)
    lo = max(i - 1, 1)
    hi = min(i + 2, n)
    ns = hi - lo + 1
    j = i - lo + 1

  end subroutine pchip_stencil

  ! Monotone piecewise cubic Hermite (PCHIP) interpolation on interval
  ! [xs(j), xs(j+1)] of a stencil from pchip_stencil (Fritsch & Butland 1984
  ! node slopes, three point one-sided slopes at the table edges; matches
  ! scipy.interpolate.PchipInterpolator). C1 continuous, no overshoot, and
  ! reproduces table nodes exactly.
  pure subroutine pchip_interp(xs, ys, ns, j, x, y)
    implicit none

    integer, intent(in) :: ns, j
    real(dp), dimension(ns), intent(in) :: xs, ys
    real(dp), intent(in) :: x
    real(dp), intent(out) :: y

    integer :: k
    real(dp), dimension(3) :: h, d
    real(dp) :: m0, m1, t, t2, t3

    if (ns == 1) then
      y = ys(1)
      return
    end if

    h(:) = 1.0_dp
    d(:) = 0.0_dp
    do k = 1, ns - 1
      h(k) = xs(k+1) - xs(k)
      d(k) = (ys(k+1) - ys(k))/h(k)
    end do

    t = (x - xs(j))/h(j)

    if (ns == 2) then
      y = ys(1) + t*(ys(2) - ys(1))
      return
    end if

    m0 = node_slope(j)
    m1 = node_slope(j+1)

    t2 = t*t
    t3 = t2*t
    y = (2.0_dp*t3 - 3.0_dp*t2 + 1.0_dp)*ys(j) &
      & + (t3 - 2.0_dp*t2 + t)*h(j)*m0 &
      & + (-2.0_dp*t3 + 3.0_dp*t2)*ys(j+1) &
      & + (t3 - t2)*h(j)*m1

  contains

    pure real(dp) function node_slope(k) result(m)
      integer, intent(in) :: k
      real(dp) :: w1, w2

      if (k == 1) then
        m = edge_slope(h(1), h(2), d(1), d(2))
      else if (k == ns) then
        m = edge_slope(h(ns-1), h(ns-2), d(ns-1), d(ns-2))
      else if (d(k-1)*d(k) <= 0.0_dp) then
        m = 0.0_dp
      else
        w1 = 2.0_dp*h(k) + h(k-1)
        w2 = h(k) + 2.0_dp*h(k-1)
        m = (w1 + w2)/(w1/d(k-1) + w2/d(k))
      end if
    end function node_slope

    pure real(dp) function edge_slope(h0, h1, d0, d1) result(m)
      real(dp), intent(in) :: h0, h1, d0, d1

      m = ((2.0_dp*h0 + h1)*d0 - h0*d1)/(h0 + h1)
      if (m*d0 <= 0.0_dp) then
        m = 0.0_dp
      else if ((d0*d1 <= 0.0_dp) .and. (abs(m) > abs(3.0_dp*d0))) then
        m = 3.0_dp*d0
      end if
    end function edge_slope

  end subroutine pchip_interp

  pure function trapz(x, y) result(r)
    !! Calculates the integral of an array y with respect to x using the trapezoid
    !! approximation. Note that the mesh spacing of x does not have to be uniform.
    real(kind=dp), intent(in)  :: x(:)         !! Variable x
    real(kind=dp), intent(in)  :: y(size(x))   !! Function y(x)
    real(kind=dp)              :: r            !! Integral ∫y(x)·dx

    ! Integrate using the trapezoidal rule
    associate(n => size(x))
      r = sum((y(1+1:n-0) + y(1+0:n-1))*(x(1+1:n-0) - x(1+0:n-1)))/2.0_dp
    end associate
  end function trapz

end module mini_ch_class
