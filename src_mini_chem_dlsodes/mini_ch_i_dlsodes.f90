module mini_ch_i_dlsodes
  use mini_ch_precision
  use mini_ch_class
  use mini_ch_chem
  implicit none

  logical, parameter :: use_stiff = .True.
  real(dp) :: nd_atm
  !$omp threadprivate(nd_atm)

  public ::  mini_ch_dlsodes, RHS_update, jac_dummy, &
    & jac_NCHO

contains

  subroutine mini_ch_dlsodes(T_in, P_in, t_end, VMR, network)
    implicit none

    real(dp), intent(in) :: T_in, P_in, t_end
    real(dp), dimension(n_sp), intent(inout) :: VMR
    character(len=200), intent(in) :: network

    integer :: ncall
    real(dp) :: P_cgs

    ! Time controls
    real(dp) :: t_begin, t_now, t_old

    ! DLSODES variables
    real(dp) :: rtol, atol
    real(dp), allocatable, dimension(:) :: y, y_old
    real(dp), allocatable, dimension(:) :: rwork
    integer, allocatable, dimension(:) :: iwork
    integer :: itol, itask, istate, iopt, mf, n_eq
    integer :: rworkdim, iworkdim

    !! Find the number density of the atmosphere
    P_cgs = P_in * 10.0_dp   ! Convert pascal to dyne cm-2
    nd_atm = P_cgs/(kb*T_in)  ! Find initial number density [cm-3] of atmosphere

    allocate(Keq(n_reac), re_f(n_reac), re_r(n_reac))

    ! First find the reverse reaction coefficents (Keq)
    call reverse_reactions(T_in)
    ! Find the forward, backward and net reaction rates
    call reaction_rates(T_in, P_cgs, nd_atm)

    ! Number of equations = n_sp - Helium
    n_eq = n_sp - 1

    ! -----------------------------------------
    ! ***  parameters for the DLSODES solver  ***
    ! -----------------------------------------

    itask = 1
    istate = 1
    iopt = 1

    ! Only NCHO has a sparse (column-wise) Jacobian for mf = 121. With jac_dummy the
    ! Jacobian is zero and DLSODES never converges, so stop instead of hanging.
    if (trim(network) /= 'NCHO') then
      print*, 'mini_ch_dlsodes: network ', trim(network), ' is not supported (NCHO only)'
      error stop 'mini_ch_dlsodes: unsupported network'
    end if

    ! Method flag
    if (use_stiff .eqv. .True.) then
      ! Problem is stiff (usual)
      ! mf = 121 - stiff (BDF), sparse; structure and values from the user JAC (column-wise)
      ! mf = 222 - structure from F, finite-difference Jacobian
      mf = 121
      rworkdim = 20 + int((2.0_dp + 1.0_dp/2.0_dp)*n_eq**2 + (11.0_dp + 9.0_dp/2.0_dp)*n_eq)
      iworkdim = 30
      allocate(rwork(rworkdim), iwork(iworkdim))

      itol = 1
      rtol = 1.0e-3_dp           ! Relative tolerances for each scalar
      atol = 1.0e-30_dp               ! Absolute tolerance for each scalar (floor value)

      rwork(:) = 0.0_dp
      iwork(:) = 0

      iwork(5) = 0               ! Max order required
      iwork(6) = 100000               ! Max number of internal steps
      iwork(7) = 1                ! Number of error messages

    else
      ! Problem is not too stiff (not typical)
      ! mf = 10 - non-stiff (Adams), functional iteration, no Jacobian
      mf = 10
      rworkdim = 20 + 16*n_eq
      iworkdim = 30
      allocate(rwork(rworkdim), iwork(iworkdim))
      itol = 1
      rtol = 1.0e-3_dp
      atol = 1.0e-30_dp

    end if

    t_begin = 0.0_dp
    t_now = t_begin

    ! Set the printing flag
    ! 0 = no printing, 1 = printing
    call xsetf(1)

    ncall = 0

    ! Scale VMR to 1 and limit
    VMR(:) = max(VMR(:)/sum(VMR(:)),1e-30_dp)

    !! Pass VMR to y array
    allocate(y(n_eq), y_old(n_eq))
    y(:) = VMR(1:n_eq)

    do while (t_now < t_end)

      y_old(:) = y(:)
      t_old = t_now

      select case(network)
      case('HO')
        call DLSODES (RHS_update, n_eq, y, t_now, t_end, itol, rtol, atol, itask, &
        & istate, iopt, rwork, rworkdim, iwork, iworkdim, jac_dummy, mf)
      case('CHO')
        call DLSODES (RHS_update, n_eq, y, t_now, t_end, itol, rtol, atol, itask, &
        & istate, iopt, rwork, rworkdim, iwork, iworkdim, jac_dummy, mf)
      case('NCHO')
        call DLSODES (RHS_update, n_eq, y, t_now, t_end, itol, rtol, atol, itask, &
        & istate, iopt, rwork, rworkdim, iwork, iworkdim, jac_NCHO, mf)
      case default
        print*, 'Invalid network provided: ', trim(network)
        stop
      end select

      ! call check_con(n_sp,y(:),y_old(:),t_now,t_old,con)
      ! if (con .eqv. .True.) then
      !   exit
      ! end if

      ncall = ncall + 1

      ! istate = -1: internal step limit reached, continue (with a fresh start every
      ! 50 calls). istate < -1: solver failure, stop. Give up after 200 calls.
      if (istate < -1) then
        print*, 'mini_ch_dlsodes: DLSODES failed, istate = ', istate, ' t = ', t_now, ' of ', t_end
        exit
      else if (ncall >= 200) then
        print*, 'mini_ch_dlsodes: DLSODES did not reach t_end after ', ncall, ' calls, t = ', t_now
        exit
      else if (mod(ncall,50) == 0) then
        istate = 1
      else if (istate == -1) then
        istate = 2
      end if

    end do

    !! Pass y to VMR array
    VMR(1:n_eq) = y(:)

    ! Scale VMR to 1 and limit
    VMR(:) = max(VMR(:)/sum(VMR(:)),1e-30_dp)

    deallocate(Keq, re_r, re_f, rwork, iwork, y, y_old)

  end subroutine mini_ch_dlsodes

  subroutine RHS_update(NEQ, time, y, f, rpar, ipar)
    implicit none

    integer, intent(in) ::  NEQ
    real(dp), intent(inout) :: time
    real(dp), dimension(NEQ), intent(inout) :: y
    real(dp), dimension(NEQ), intent(inout) :: f
    real(dp), intent(inout) :: rpar
    integer, intent(inout) :: ipar

    integer :: i, k, j
    real(dp) :: msum, msum2, frate, rrate
    real(dp) :: net
    real(dp), dimension(NEQ) :: f_sum, f_comp

    !! Convert VMR to number density for rate calculations
    y(:) = y(:) * nd_atm

    ! Calculate the rate of change of number density for all species [cm-3/s]
    ! this is the f vector
    f_sum(:) = 0.0_dp
    f_comp(:) = 0.0_dp

    ! Loop through reactions add rates to the f array
    do i = 1, n_reac
      ! Do the forward and backward flux calculation for each speices in the reaction

      ! Find number density multiple for reactants in reaction
      msum = y(re(i)%gi_re(1))
      do k = 2, re(i)%n_re
         msum = msum * y(re(i)%gi_re(k))
      end do

      ! Find number density multiple for products in reaction
      msum2 = y(re(i)%gi_pr(1))
      do k = 2, re(i)%n_pr
         msum2 = msum2 * y(re(i)%gi_pr(k))
      end do

      if (re(i)%re_t == 3) then
        ! Mutliply both msum and msum2 by atmosphere nd if neutral body involved
        msum = msum * nd_atm
        msum2 = msum2 * nd_atm
      end if

      frate = msum * re_f(i)
      rrate = msum2 * re_r(i)

      net = frate - rrate

      !! Perform the Kahan-Babushka-Neumaier compensation sum algorithm
      ! This is slightly slower than peicewise addition for small timesteps, but faster for larger timesteps, 
      ! and more general (should work for all networks)

      !! Add the product rates
      do j = 1, re(i)%n_pr
        call add_neumaier(f_sum(re(i)%gi_pr(j)), f_comp(re(i)%gi_pr(j)), net)
      end do

      !! Add the reactant rates
      do j = 1, re(i)%n_re
        call add_neumaier(f_sum(re(i)%gi_re(j)), f_comp(re(i)%gi_re(j)), -net)
      end do

    end do

    !! Sum product and reactant rates to get net rate for species
    f(:) = f_sum(:) + f_comp(:)

    !! Convert rates and number density to VMR for integration
    f(:) = f(:)/nd_atm
    y(:) = y(:)/nd_atm

  end subroutine RHS_update

  subroutine add_neumaier(sum_val, comp_val, add_val)
    implicit none

    real(dp), intent(inout) :: sum_val, comp_val
    real(dp), intent(in) :: add_val

    real(dp) :: t

    t = sum_val + add_val
    if (abs(sum_val) >= abs(add_val)) then
      comp_val = comp_val + (sum_val - t) + add_val
    else
      comp_val = comp_val + (add_val - t) + sum_val
    end if
    sum_val = t

  end subroutine add_neumaier

  subroutine jac_dummy(NEQ, T, Y, J, IAN, JAN, PDJ)
    implicit none
    integer, intent(in) :: NEQ, J
    real(dp), intent(in) :: T
    real(dp), dimension(NEQ), intent(in) :: Y, IAN, JAN
    real(dp), dimension(NEQ), intent(inout) :: PDJ
  end subroutine jac_dummy
 
  subroutine jac_NCHO(NEQ, T, y, j, IAN, JAN, dfy)
    implicit none
    integer, intent(in) :: NEQ, j
    real(dp), intent(in) :: T
    real(dp), dimension(NEQ), intent(in) :: IAN, JAN
    real(dp), dimension(NEQ), intent(inout) :: y, dfy


    !! Convert to real number density for Jacobian calculations
    y(:) = y(:) * nd_atm

    select case(j)
    case(1)
      dfy(1) = -re_f(1)*y(2) - re_f(2)*y(5) - re_r(3)*y(4)
      dfy(2) = -re_f(1)*y(2) + re_r(3)*y(4)
      dfy(3) = re_f(1)*y(2)
      dfy(4) = re_f(1)*y(2) + re_f(2)*y(5) - re_r(3)*y(4)
      dfy(5) = -re_f(2)*y(5)
      dfy(6) = re_f(2)*y(5)
      dfy(7) = re_r(3)*y(4)
      ! dfy(8) = 0.0_dp
      ! dfy(9) = 0.0_dp
      ! dfy(10) = 0.0_dp
      ! dfy(11) = 0.0_dp
      ! dfy(12) = 0.0_dp

    case(2)
      dfy(1) = -re_f(1)*y(1) + re_f(3)*y(7)
      dfy(2) = -nd_atm*re_r(4) - 9.0_dp*re_r(5)*y(2)**2*y(5) - &
        & 9.0_dp*re_r(6)*y(2)**2*y(9) - 9.0_dp*re_r(8)*y(11)*y(2)**2 - &
        & 9.0_dp*re_r(9)*y(12)*y(2)**2 - re_f(1)*y(1) - re_f(3)*y(7)
      dfy(3) = 3.0_dp*re_r(5)*y(2)**2*y(5) + re_f(1)*y(1)
      dfy(4) = 2.0_dp*nd_atm*re_r(4) + re_f(1)*y(1) + re_f(3)*y(7)
      dfy(5) = -3.0_dp*re_r(5)*y(2)**2*y(5)
      ! dfy(6) = 0.0_dp
      dfy(7) = -re_f(3)*y(7)
      dfy(8) = 3.0_dp*re_r(5)*y(2)**2*y(5) + 6.0_dp*re_r(6)*y(2)**2*y(9) + &
        & 3.0_dp*re_r(9)*y(12)*y(2)**2
      dfy(9) = -3.0_dp*re_r(6)*y(2)**2*y(9)
      dfy(10) = 6.0_dp*re_r(8)*y(11)*y(2)**2 + 3.0_dp*re_r(9)*y(12)*y(2)**2
      dfy(11) = -3.0_dp*re_r(8)*y(11)*y(2)**2
      dfy(12) = -3.0_dp*re_r(9)*y(12)*y(2)**2

    case(3)
      dfy(1) = re_r(1)*y(4)
      dfy(2) = re_r(1)*y(4) + 3.0_dp*re_f(5)*y(8)
      dfy(3) = -re_r(7)*y(9) - re_r(10)*y(12) - re_r(1)*y(4) - re_f(5)*y(8)
      dfy(4) = -re_r(1)*y(4)
      dfy(5) = re_r(7)*y(9) + re_r(10)*y(12) + re_f(5)*y(8)
      ! dfy(6) = 0.0_dp
      ! dfy(7) = 0.0_dp
      dfy(8) = re_r(7)*y(9) - re_f(5)*y(8)
      dfy(9) = -re_r(7)*y(9)
      dfy(10) = re_r(10)*y(12)
      ! dfy(11) = 0.0_dp
      dfy(12) = -re_r(10)*y(12)

    case(4)
      dfy(1) = re_r(1)*y(3) + re_r(2)*y(6) - re_r(3)*y(1)
      dfy(2) = 2.0_dp*nd_atm*re_f(4)*y(4) + re_r(1)*y(3) + re_r(3)*y(1)
      dfy(3) = -re_r(1)*y(3)
      dfy(4) = -4.0_dp*nd_atm*re_f(4)*y(4) - re_r(1)*y(3) - &
        & re_r(2)*y(6) - re_r(3)*y(1)
      dfy(5) = re_r(2)*y(6)
      dfy(6) = -re_r(2)*y(6)
      dfy(7) = re_r(3)*y(1)
      ! dfy(8) = 0.0_dp
      ! dfy(9) = 0.0_dp
      ! dfy(10) = 0.0_dp
      ! dfy(11) = 0.0_dp
      ! dfy(12) = 0.0_dp

    case(5)
      dfy(1) = -re_f(2)*y(1)
      dfy(2) = -3.0_dp*re_r(5)*y(2)**3
      dfy(3) = re_r(5)*y(2)**3 + re_f(7)*y(8) + re_f(10)*y(10)
      dfy(4) = re_f(2)*y(1)
      dfy(5) = -re_r(5)*y(2)**3 - re_f(7)*y(8) - re_f(10)*y(10) - re_f(2)*y(1)
      dfy(6) = re_f(2)*y(1)
      ! dfy(7) = 0.0_dp
      dfy(8) = re_r(5)*y(2)**3 - re_f(7)*y(8)
      dfy(9) = re_f(7)*y(8)
      dfy(10) = -re_f(10)*y(10)
      ! dfy(11) = 0.0_dp
      dfy(12) = re_f(10)*y(10)

    case(6)
      dfy(1) = re_r(2)*y(4)
      ! dfy(2) = 0.0_dp
      ! dfy(3) = 0.0_dp
      dfy(4) = -re_r(2)*y(4)
      dfy(5) = re_r(2)*y(4)
      dfy(6) = -re_r(2)*y(4)
      ! dfy(7) = 0.0_dp
      ! dfy(8) = 0.0_dp
      ! dfy(9) = 0.0_dp
      ! dfy(10) = 0.0_dp
      ! dfy(11) = 0.0_dp
      ! dfy(12) = 0.0_dp

    case(7)
      dfy(1) = re_f(3)*y(2)
      dfy(2) = -re_f(3)*y(2)
      ! dfy(3) = 0.0_dp
      dfy(4) = re_f(3)*y(2)
      ! dfy(5) = 0.0_dp
      ! dfy(6) = 0.0_dp
      dfy(7) = -re_f(3)*y(2)
      ! dfy(8) = 0.0_dp
      ! dfy(9) = 0.0_dp
      ! dfy(10) = 0.0_dp
      ! dfy(11) = 0.0_dp
      ! dfy(12) = 0.0_dp

    case(8)
      ! dfy(1) = 0.0_dp
      dfy(2) = 6.0_dp*re_f(6)*y(8) + 3.0_dp*re_f(9)*y(10) + 3.0_dp*re_f(5)*y(3)
      dfy(3) = re_f(7)*y(5) - re_f(5)*y(3)
      ! dfy(4) = 0.0_dp
      dfy(5) = -re_f(7)*y(5) + re_f(5)*y(3)
      ! dfy(6) = 0.0_dp
      ! dfy(7) = 0.0_dp
      dfy(8) = -4.0_dp*re_f(6)*y(8) - re_f(7)*y(5) - re_f(9)*y(10) - re_f(5)*y(3)
      dfy(9) = 2.0_dp*re_f(6)*y(8) + re_f(7)*y(5)
      dfy(10) = -re_f(9)*y(10)
      ! dfy(11) = 0.0_dp
      dfy(12) = re_f(9)*y(10)

    case(9)
      ! dfy(1) = 0.0_dp
      dfy(2) = -3.0_dp*re_r(6)*y(2)**3
      dfy(3) = -re_r(7)*y(3)
      ! dfy(4) = 0.0_dp
      dfy(5) = re_r(7)*y(3)
      ! dfy(6) = 0.0_dp
      ! dfy(7) = 0.0_dp
      dfy(8) = 2.0_dp*re_r(6)*y(2)**3 + re_r(7)*y(3)
      dfy(9) = -re_r(6)*y(2)**3 - re_r(7)*y(3)
      ! dfy(10) = 0.0_dp
      ! dfy(11) = 0.0_dp
      ! dfy(12) = 0.0_dp

    case(10)
      ! dfy(1) = 0.0_dp
      dfy(2) = 6.0_dp*re_f(8)*y(10) + 3.0_dp*re_f(9)*y(8)
      dfy(3) = re_f(10)*y(5)
      ! dfy(4) = 0.0_dp
      dfy(5) = -re_f(10)*y(5)
      ! dfy(6) = 0.0_dp
      ! dfy(7) = 0.0_dp
      dfy(8) = -re_f(9)*y(8)
      ! dfy(9) = 0.0_dp
      dfy(10) = -4.0_dp*re_f(8)*y(10) - re_f(9)*y(8) - re_f(10)*y(5)
      dfy(11) = 2.0_dp*re_f(8)*y(10)
      dfy(12) = re_f(9)*y(8) + re_f(10)*y(5)

    case(11)
      ! dfy(1) = 0.0_dp
      dfy(2) = -3.0_dp*re_r(8)*y(2)**3
      ! dfy(3) = 0.0_dp
      ! dfy(4) = 0.0_dp
      ! dfy(5) = 0.0_dp
      ! dfy(6) = 0.0_dp
      ! dfy(7) = 0.0_dp
      ! dfy(8) = 0.0_dp
      ! dfy(9) = 0.0_dp
      dfy(10) = 2.0_dp*re_r(8)*y(2)**3
      dfy(11) = -re_r(8)*y(2)**3
      ! dfy(12) = 0.0_dp

    case(12)   
      ! dfy(1) = 0.0_dp
      dfy(2) = -3.0_dp*re_r(9)*y(2)**3
      dfy(3) = -re_r(10)*y(3)
      ! dfy(4) = 0.0_dp
      dfy(5) = re_r(10)*y(3)
      ! dfy(6) = 0.0_dp
      ! dfy(7) = 0.0_dp
      dfy(8) = re_r(9)*y(2)**3
      ! dfy(9) = 0.0_dp
      dfy(10) = re_r(9)*y(2)**3 + re_r(10)*y(3)
      ! dfy(11) = 0.0_dp
      dfy(12) = -re_r(9)*y(2)**3 - re_r(10)*y(3)

    case default
      print*, 'Jacobian out of bounds: ', NEQ, j
      stop
    end select

    !! Return y to VMR
    y(:) = y(:)/nd_atm

  end subroutine jac_NCHO

  ! subroutine jac_CHO(NEQ, T, Y, J, IAN, JAN, PDJ)
  !   implicit none
  !   integer, intent(in) :: NEQ, J
  !   real(dp), intent(in) :: T
  !   real(dp), dimension(NEQ), intent(in) :: Y, IAN, JAN
  !   real(dp), dimension(NEQ), intent(inout) :: PDJ

  !   pdj(1,1) = -re_f(1)*y(2) - re_f(2)*y(5) - re_r(3)*y(4)
  !   pdj(1,2) = -re_f(1)*y(1) + re_f(3)*y(7)
  !   pdj(1,3) = re_r(1)*y(4)
  !   pdj(1,4) = re_r(1)*y(3) + re_r(2)*y(6) - re_r(3)*y(1)
  !   pdj(1,5) = -re_f(2)*y(1)
  !   pdj(1,6) = re_r(2)*y(4)
  !   pdj(1,7) = re_f(3)*y(2)
  !   pdj(1,8) = 0.0_dp
  !   pdj(1,9) = 0.0_dp
  !   pdj(2,1) = -re_f(1)*y(2) + re_r(3)*y(4)
  !   pdj(2,2) = -nd_atm*re_r(4) - 9.0_dp*re_r(5)*y(2)**2*y(5) - &
  !   & 9.0_dp*re_r(6)*y(2)**2*y(9) - re_f(1)*y(1) - re_f(3)*y(7)
  !   pdj(2,3) = re_r(1)*y(4) + 3.0_dp*re_f(5)*y(8)
  !   pdj(2,4) = 2.0_dp*nd_atm*re_f(4)*y(4) + re_r(1)*y(3) + re_r(3)*y(1)
  !   pdj(2,5) = -3.0_dp*re_r(5)*y(2)**3
  !   pdj(2,6) = 0.0_dp
  !   pdj(2,7) = -re_f(3)*y(2)
  !   pdj(2,8) = 6.0_dp*re_f(6)*y(8) + 3.0_dp*re_f(5)*y(3)
  !   pdj(2,9) = -3.0_dp*re_r(6)*y(2)**3
  !   pdj(3,1) = re_f(1)*y(2)
  !   pdj(3,2) = 3.0_dp*re_r(5)*y(2)**2*y(5) + re_f(1)*y(1)
  !   pdj(3,3) = -re_r(7)*y(9) - re_r(1)*y(4) - re_f(5)*y(8)
  !   pdj(3,4) = -re_r(1)*y(3)
  !   pdj(3,5) = re_r(5)*y(2)**3 + re_f(7)*y(8)
  !   pdj(3,6) = 0.0_dp
  !   pdj(3,7) = 0.0_dp
  !   pdj(3,8) = re_f(7)*y(5) - re_f(5)*y(3)
  !   pdj(3,9) = -re_r(7)*y(3)
  !   pdj(4,1) = re_f(1)*y(2) + re_f(2)*y(5) - re_r(3)*y(4)
  !   pdj(4,2) = 2.0_dp*nd_atm*re_r(4) + re_f(1)*y(1) + re_f(3)*y(7)
  !   pdj(4,3) = -re_r(1)*y(4)
  !   pdj(4,4) = -4.0_dp*nd_atm*re_f(4)*y(4) - re_r(1)*y(3) - re_r(2)*y(6) - re_r(3)*y(1)
  !   pdj(4,5) = re_f(2)*y(1)
  !   pdj(4,6) = -re_r(2)*y(4)
  !   pdj(4,7) = re_f(3)*y(2)
  !   pdj(4,8) = 0.0_dp
  !   pdj(4,9) = 0.0_dp
  !   pdj(5,1) = -re_f(2)*y(5)
  !   pdj(5,2) = -3.0_dp*re_r(5)*y(2)**2*y(5)
  !   pdj(5,3) = re_r(7)*y(9) + re_f(5)*y(8)
  !   pdj(5,4) = re_r(2)*y(6)
  !   pdj(5,5) = -re_r(5)*y(2)**3 - re_f(7)*y(8) - re_f(2)*y(1)
  !   pdj(5,6) = re_r(2)*y(4)
  !   pdj(5,7) = 0.0_dp
  !   pdj(5,8) = -re_f(7)*y(5) + re_f(5)*y(3)
  !   pdj(5,9) = re_r(7)*y(3)
  !   pdj(6,1) = re_f(2)*y(5)
  !   pdj(6,2) = 0.0_dp
  !   pdj(6,3) = 0.0_dp
  !   pdj(6,4) = -re_r(2)*y(6)
  !   pdj(6,5) = re_f(2)*y(1)
  !   pdj(6,6) = -re_r(2)*y(4)
  !   pdj(6,7) = 0.0_dp
  !   pdj(6,8) = 0.0_dp
  !   pdj(6,9) = 0.0_dp
  !   pdj(7,1) = re_r(3)*y(4)
  !   pdj(7,2) = -re_f(3)*y(7)
  !   pdj(7,3) = 0.0_dp
  !   pdj(7,4) = re_r(3)*y(1)
  !   pdj(7,5) = 0.0_dp
  !   pdj(7,6) = 0.0_dp
  !   pdj(7,7) = -re_f(3)*y(2)
  !   pdj(7,8) = 0.0_dp
  !   pdj(7,9) = 0.0_dp
  !   pdj(8,1) = 0.0_dp
  !   pdj(8,2) = 3.0_dp*re_r(5)*y(2)**2*y(5) + 6.0_dp*re_r(6)*y(2)**2*y(9)
  !   pdj(8,3) = re_r(7)*y(9) - re_f(5)*y(8)
  !   pdj(8,4) = 0.0_dp
  !   pdj(8,5) = re_r(5)*y(2)**3 - re_f(7)*y(8)
  !   pdj(8,6) = 0.0_dp
  !   pdj(8,7) = 0.0_dp
  !   pdj(8,8) = -4.0_dp*re_f(6)*y(8) - re_f(7)*y(5) - re_f(5)*y(3)
  !   pdj(8,9) = 2.0_dp*re_r(6)*y(2)**3 + re_r(7)*y(3)
  !   pdj(9,1) = 0.0_dp
  !   pdj(9,2) = -3.0_dp*re_r(6)*y(2)**2*y(9)
  !   pdj(9,3) = -re_r(7)*y(9)
  !   pdj(9,4) = 0.0_dp
  !   pdj(9,5) = re_f(7)*y(8)
  !   pdj(9,6) = 0.0_dp
  !   pdj(9,7) = 0.0_dp
  !   pdj(9,8) = 2.0_dp*re_f(6)*y(8) + re_f(7)*y(5)
  !   pdj(9,9) = -re_r(6)*y(2)**3 - re_r(7)*y(3)

  ! end subroutine jac_CHO

  ! subroutine jac_HO(NEQ, T, Y, J, IAN, JAN, PDJ)
  !   implicit none
  !   integer, intent(in) :: NEQ, J
  !   real(dp), intent(in) :: T
  !   real(dp), dimension(NEQ), intent(in) :: Y, IAN, JAN
  !   real(dp), dimension(NEQ), intent(inout) :: PDJ

  !   pdj(1, 1) = -re_f(1)*y(2) - re_r(2)*y(4)
  !   pdj(1, 2) = -re_f(1)*y(1) + re_f(2)*y(5)
  !   pdj(1, 3) = re_r(1)*y(4)
  !   pdj(1, 4) = re_r(1)*y(3) - re_r(2)*y(1)
  !   pdj(1, 5) = re_f(2)*y(2)
  !   pdj(2, 1) = -re_f(1)*y(2) + re_r(2)*y(4)
  !   pdj(2, 2) = -nd_atm*re_r(3) - re_f(1)*y(1) - re_f(2)*y(5)
  !   pdj(2, 3) = re_r(1)*y(4)
  !   pdj(2, 4) = 2.0_dp*nd_atm*re_f(3)*y(4) + re_r(1)*y(3) + re_r(2)*y(1)
  !   pdj(2, 5) = -re_f(2)*y(2)
  !   pdj(3, 1) = re_f(1)*y(2)
  !   pdj(3, 2) = re_f(1)*y(1)
  !   pdj(3, 3) = -re_r(1)*y(4)
  !   pdj(3, 4) = -re_r(1)*y(3)
  !   pdj(3, 5) = 0.0_dp
  !   pdj(4, 1) = re_f(1)*y(2) - re_r(2)*y(4)
  !   pdj(4, 2) = 2.0_dp*nd_atm*re_r(3) + re_f(1)*y(1) + re_f(2)*y(5)
  !   pdj(4, 3) = -re_r(1)*y(4)
  !   pdj(4, 4) = -4.0_dp*nd_atm*re_f(3)*y(4) - re_r(1)*y(3) - re_r(2)*y(1)
  !   pdj(4, 5) = re_f(2)*y(2)
  !   pdj(5, 1) = re_r(2)*y(4)
  !   pdj(5, 2) = -re_f(2)*y(5)
  !   pdj(5, 3) = 0.0_dp
  !   pdj(5, 4) = re_r(2)*y(1)
  !   pdj(5, 5) = -re_f(2)*y(2)

  ! end subroutine jac_HO

end module mini_ch_i_dlsodes
