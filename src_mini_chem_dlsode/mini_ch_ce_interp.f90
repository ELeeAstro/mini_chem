module mini_ch_ce_interp
  use, intrinsic :: iso_fortran_env
  implicit none

  !! Precision variables
  integer, parameter :: dp = REAL64

  logical :: first_call = .True.
  character(len=200), private :: loaded_table = ''

  ! T, P and vmr data arrays from table
  integer :: nT, nP, npoint, nmol
  character(len=10), allocatable, dimension(:) :: m_name
  real(dp), allocatable, dimension(:) :: T_t, P_t, lP_t, lT_t
  real(dp), allocatable, dimension(:,:) :: mu_t
  real(dp), allocatable, dimension(:,:,:) :: vmr_t

  public :: interp_ce_table
  private :: first_call, read_ce_table, pchip_stencil, pchip_interp, locate

  contains

  subroutine interp_ce_table(n_sp, T_in, P_in, VMR, mu, table, sp_names)
    implicit none

    integer, intent(in) :: n_sp
    real(dp), intent(in) :: T_in, P_in
    character(len=200), intent(in) :: table

    real(dp), intent(out) :: mu
    real(dp), dimension(n_sp), intent(out) :: VMR
    ! Optional network species names: when given, VMR(m) is taken from the
    ! table column with the same name. Without it, columns are used in order.
    character(len=*), dimension(n_sp), intent(in), optional :: sp_names

    integer :: k
    integer, dimension(n_sp) :: sp_idx

    integer :: m, ip_lo, ip_hi, nPs, jP, it_lo, it_hi, nTs, jT
    real(dp) :: lP_in, lT_in, y_out, T_eval, P_eval
    real(dp), dimension(4) :: mua, xa

    if (first_call .or. trim(table) /= trim(loaded_table)) then
      if (allocated(m_name)) then
        deallocate(m_name,T_t,P_t,mu_t,vmr_t,lT_t,lP_t)
      end if
      call read_ce_table(table)
      loaded_table = table
      first_call = .False.
    end if
    if (n_sp > nmol) error stop 'Requested more species than the IC table contains'

    if (present(sp_names)) then
      do m = 1, n_sp
        sp_idx(m) = 0
        do k = 1, nmol
          if (trim(adjustl(m_name(k))) == trim(adjustl(sp_names(m)))) then
            sp_idx(m) = k
            exit
          end if
        end do
        if (sp_idx(m) == 0) then
          print*, 'interp_ce_table: species ', trim(sp_names(m)), ' not found in ', trim(table)
          error stop 'interp_ce_table: species missing from IC table'
        end if
      end do
    else
      if (n_sp > nmol) error stop 'Requested more species than the IC table contains'
      do m = 1, n_sp
        sp_idx(m) = m
      end do
    end if

    T_eval = min(max(T_in, T_t(1)), T_t(nT))
    P_eval = min(max(P_in/1e5_dp, P_t(1)), P_t(nP))

    ! log input T and P
    lP_in = log10(P_eval)
    lT_in = log10(T_eval)

    ! Monotone PCHIP interpolation: along log P at each T node of the stencil,
    ! then along log T
    call pchip_stencil(lP_t, nP, lP_in, ip_lo, nPs, jP)
    call pchip_stencil(lT_t, nT, lT_in, it_lo, nTs, jT)
    ip_hi = ip_lo + nPs - 1
    it_hi = it_lo + nTs - 1

    do k = 1, nTs
      call pchip_interp(lP_t(ip_lo:ip_hi), mu_t(ip_lo:ip_hi,it_lo+k-1), nPs, jP, lP_in, mua(k))
    end do
    call pchip_interp(lT_t(it_lo:it_hi), mua(1:nTs), nTs, jT, lT_in, mu)

    do m = 1, n_sp
      do k = 1, nTs
        call pchip_interp(lP_t(ip_lo:ip_hi), vmr_t(sp_idx(m),ip_lo:ip_hi,it_lo+k-1), nPs, jP, lP_in, xa(k))
      end do
      call pchip_interp(lT_t(it_lo:it_hi), xa(1:nTs), nTs, jT, lT_in, y_out)
      VMR(m) = 10.0_dp**y_out
    end do

  end subroutine interp_ce_table

  subroutine read_ce_table(table)
    implicit none

    character(len=200), intent(in) :: table

    integer :: i, j, u

    !! Read T and P grid from file + mu and VMR data

    open(newunit=u, file=trim(table),action='read',form='formatted',status='old')

    read(u,*) nT, nP, npoint, nmol

    !print*, np, nmol

    allocate(m_name(nmol))
    read(u,*) (m_name(i),i=1,nmol)

    allocate(T_t(nT))
    read(u,*) (T_t(i),i=1,nT)

    allocate(P_t(nP))
    read(u,*) (P_t(i),i=1,nP)

    allocate(mu_t(nP,nT), vmr_t(nmol,nP,nT))
    do i = 1, nT
      do j = 1, nP
        read(u,*) mu_t(j,i), vmr_t(1:nmol,j,i)
        vmr_t(:,j,i) = log10(max(vmr_t(:,j,i),1e-99_dp))
      end do
    end do

    ! Log10 arrays of T-p grid
    allocate(lT_t(nT),lP_t(nP))
    lT_t = log10(T_t)
    lP_t = log10(P_t)

    close(u)

  end subroutine read_ce_table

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


  subroutine locate(arr, n, var, idx)
    implicit none

    integer, intent(in) :: n
    integer, intent(out) :: idx
    real(dp), dimension(n), intent(in) :: arr
    real(dp), intent(in) ::  var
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

end module mini_ch_ce_interp
