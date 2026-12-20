module mini_ch_i_dlsode
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mini_ch_precision
  use mini_ch_class
  use mini_ch_chem
  implicit none

  logical, parameter :: use_stiff = .True.
  ! Electron reservoir relaxation time [s]; illustrative, not calibrated kinetics.
  real(dp), parameter :: tau_e = 1.0e3_dp
  real(dp) :: nd_atm
  logical, private :: relax_e_active = .False.
  real(dp), private :: charge_eq_vmr = 0.0_dp
  !$omp threadprivate(nd_atm)
  !$omp threadprivate(relax_e_active, charge_eq_vmr)

  public ::  mini_ch_dlsode, RHS_update, jac_dummy, &
    & jac_HO, jac_CHO, jac_NCHO, jac_H_ion

contains

  subroutine mini_ch_dlsode(T_in, P_in, t_end, VMR, network, vmr_e_eq, vmr_hm_eq)
    implicit none

    real(dp), intent(in) :: T_in, P_in, t_end
    real(dp), dimension(n_sp), intent(inout) :: VMR
    character(len=200), intent(in) :: network
    real(dp), optional, intent(in) :: vmr_e_eq, vmr_hm_eq

    integer :: ncall
    real(dp) :: P_cgs

    ! Time controls
    real(dp) :: t_begin, t_now, t_old

    ! DLSODE variables
    real(dp) :: rtol, atol
    real(dp), allocatable, dimension(:) :: y, y_old
    real(dp), allocatable, dimension(:) :: rwork
    integer, allocatable, dimension(:) :: iwork
    integer :: itol, itask, istate, iopt, mf, n_eq
    integer :: rworkdim, iworkdim

    ! Reset on every call, so a previous cell's target cannot leak into this one.
    relax_e_active = .False.
    charge_eq_vmr = 0.0_dp
    if (present(vmr_hm_eq) .and. .not.present(vmr_e_eq)) then
      error stop 'vmr_hm_eq requires vmr_e_eq'
    end if
    if (present(vmr_e_eq)) then
      if (trim(network) /= 'H_ion') error stop 'Electron relaxation requires H_ion'
      if (n_sp /= 5) error stop 'Electron relaxation expects five H_ion species'
      if (trim(g_sp(3)%c) /= 'e' .or. trim(g_sp(4)%c) /= 'H_m') then
        error stop 'Electron relaxation expects e and H_m at indices 3 and 4'
      end if
      if (.not.ieee_is_finite(vmr_e_eq)) error stop 'Nonfinite vmr_e_eq'
      if (vmr_e_eq < 0.0_dp .or. vmr_e_eq > 1.0_dp) error stop 'Invalid vmr_e_eq'
      charge_eq_vmr = vmr_e_eq
      if (present(vmr_hm_eq)) then
        if (.not.ieee_is_finite(vmr_hm_eq)) error stop 'Nonfinite vmr_hm_eq'
        if (vmr_hm_eq < 0.0_dp .or. vmr_hm_eq > 1.0_dp) error stop 'Invalid vmr_hm_eq'
        charge_eq_vmr = charge_eq_vmr + vmr_hm_eq
      end if
      if (charge_eq_vmr > 1.0_dp) error stop 'Equilibrium charge VMR exceeds one'
      if (tau_e <= 0.0_dp) error stop 'tau_e must be positive'
      relax_e_active = .True.
    end if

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
    ! ***  parameters for the DLSODE solver  ***
    ! -----------------------------------------

    itask = 1
    istate = 1
    iopt = 1

    ! Method flag
    if (use_stiff .eqv. .True.) then
      ! Problem is stiff (usual)
      ! mf = 21 - stiff (BDF), user-supplied full Jacobian
      ! mf = 22 - stiff (BDF), internally generated (finite-difference) full Jacobian
      mf = 21
      rworkdim = 22 +  9*n_eq + n_eq**2
      iworkdim = 20 + n_eq
      allocate(rwork(rworkdim), iwork(iworkdim))

      itol = 1
      rtol = 1.0e-3_dp           ! Relative tolerances for each scalar
      atol = 1.0e-30_dp               ! Absolute tolerance for each scalar (floor value)

      rwork(:) = 0.0_dp
      iwork(:) = 0

      rwork(1) = 0.0_dp               ! Critical T value (don't integrate past time here)
      rwork(5) = 0.0_dp              ! H0: 0 = DLSODE chooses the initial step
      rwork(6) = 0.0_dp       ! Maximum timestep

      iwork(5) = 0               ! Max order required
      iwork(6) = 100000               ! Max number of internal steps
      iwork(7) = 1                ! Number of error messages

    else
      ! Problem is not too stiff (not typical)
      ! mf = 11 - non-stiff (Adams), user-supplied full Jacobian
      mf = 11
      rworkdim = 22 + 16*n_eq + 2*n_eq**2
      iworkdim = 30 + n_eq
      allocate(rwork(rworkdim), iwork(iworkdim))
      itol = 1
      rtol = 1.0e-3_dp
      atol = 1.0e-30_dp

      rwork(1) = t_end

      rwork(5:10) = 0.0_dp
      iwork(5:10) = 0

      rwork(5) = 1.0e-30_dp
      rwork(6) = t_end
      iwork(6) = 100000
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
      case('H_ion')
        call DLSODE (RHS_update, n_eq, y, t_now, t_end, itol, rtol, atol, itask, &
        & istate, iopt, rwork, rworkdim, iwork, iworkdim, jac_H_ion, mf)
      case('HO')
        call DLSODE (RHS_update, n_eq, y, t_now, t_end, itol, rtol, atol, itask, &
        & istate, iopt, rwork, rworkdim, iwork, iworkdim, jac_HO, mf)
      case('CHO')
        call DLSODE (RHS_update, n_eq, y, t_now, t_end, itol, rtol, atol, itask, &
        & istate, iopt, rwork, rworkdim, iwork, iworkdim, jac_CHO, mf)
      case('NCHO')
        call DLSODE (RHS_update, n_eq, y, t_now, t_end, itol, rtol, atol, itask, &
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
        print*, 'mini_ch_dlsode: DLSODE failed, istate = ', istate, ' t = ', t_now, ' of ', t_end
        exit
      else if (ncall >= 200) then
        print*, 'mini_ch_dlsode: DLSODE did not reach t_end after ', ncall, ' calls, t = ', t_now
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

  end subroutine mini_ch_dlsode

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

    ! Calculate the rate of change of number density for all species [cm-3/s] this is the f vector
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
    if (relax_e_active) then
      ! FastChem gives the total negative-charge target e_eq + H_m_eq.
      ! Only free electrons exchange with the unresolved positive-ion reservoir.
      ! Limit the target to zero when H_m alone exceeds the total-charge target.
      f(3) = f(3) + (max(charge_eq_vmr-y(4),0.0_dp)-y(3))/tau_e
    end if
 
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

  subroutine jac_dummy (NEQ, X, Y, ML, MU, PD, NROWPD)
    implicit none
    integer, intent(in) :: NEQ, ML, MU, NROWPD
    real(dp), intent(in) :: X
    real(dp), dimension(NEQ), intent(inout) :: Y
    real(dp), dimension(NROWPD, NEQ), intent(inout) :: PD
  end subroutine jac_dummy

  subroutine jac_H_ion(N, X, Y, ML, MU, DFY, NROWPD)
    ! Analytic derivative of the reaction-list mass-action RHS at fixed T/P.
    ! Differentiating each occurrence handles repeated H/e species, including
    ! zero abundances, without dividing by Y or modifying the solver state.
    implicit none
    integer, intent(in) :: N, ML, MU, NROWPD
    real(dp), intent(in) :: X, Y(N)
    real(dp), intent(out) :: DFY(NROWPD,N)
    real(dp) :: density(N), dnet(N), term, bath
    integer :: i, j, k, col, row

    density = Y*nd_atm
    DFY = 0.0_dp
    do i=1,n_reac
      bath = 1.0_dp
      if (re(i)%re_t == 3) bath = nd_atm
      dnet = 0.0_dp
      do j=1,re(i)%n_re
        col = re(i)%gi_re(j)
        term = re_f(i)*bath
        do k=1,re(i)%n_re
          if (k /= j) term = term*density(re(i)%gi_re(k))
        end do
        dnet(col) = dnet(col) + term
      end do
      do j=1,re(i)%n_pr
        col = re(i)%gi_pr(j)
        term = re_r(i)*bath
        do k=1,re(i)%n_pr
          if (k /= j) term = term*density(re(i)%gi_pr(k))
        end do
        dnet(col) = dnet(col) - term
      end do
      do j=1,re(i)%n_pr
        row = re(i)%gi_pr(j)
        DFY(row,:) = DFY(row,:) + dnet
      end do
      do j=1,re(i)%n_re
        row = re(i)%gi_re(j)
        DFY(row,:) = DFY(row,:) - dnet
      end do
    end do
    if (relax_e_active) then
      DFY(3,3) = DFY(3,3) - 1.0_dp/tau_e
      if (charge_eq_vmr > Y(4)) DFY(3,4) = DFY(3,4) - 1.0_dp/tau_e
    end if
    ! f_VMR = f_density/nd_atm and density = Y*nd_atm: factors cancel.
    ! No derivatives of the wrapper's post-integration VMR normalization belong here.
  end subroutine jac_H_ion

  subroutine jac_NCHO(N, X, Y, ML, MU, DFY, NROWPD)
    implicit none
    integer, intent(in) :: N, ML, MU, NROWPD
    real(dp), intent(in) :: X
    real(dp), dimension(N), intent(inout) :: Y
    real(dp), dimension(NROWPD, N), intent(out) :: DFY

    !! Convert to real number density for Jacobian calculations
    y(:) = y(:) * nd_atm

    dfy(1,1) = -re_f(1)*y(2) - re_f(2)*y(5) - re_r(3)*y(4)
    dfy(1,2) = -re_f(1)*y(1) + re_f(3)*y(7)
    dfy(1,3) = re_r(1)*y(4)
    dfy(1,4) = re_r(1)*y(3) + re_r(2)*y(6) - re_r(3)*y(1)
    dfy(1,5) = -re_f(2)*y(1)
    dfy(1,6) = re_r(2)*y(4)
    dfy(1,7) = re_f(3)*y(2)
    dfy(1,8) = 0.0_dp
    dfy(1,9) = 0.0_dp
    dfy(1,10) = 0.0_dp
    dfy(1,11) = 0.0_dp
    dfy(1,12) = 0.0_dp
    dfy(2,1) = -re_f(1)*y(2) + re_r(3)*y(4)
    dfy(2,2) = -nd_atm*re_r(4) - 9.0_dp*re_r(5)*y(2)**2*y(5) - &
      & 9.0_dp*re_r(6)*y(2)**2*y(9) - 9.0_dp*re_r(8)*y(11)*y(2)**2 - &
      & 9.0_dp*re_r(9)*y(12)*y(2)**2 - re_f(1)*y(1) - re_f(3)*y(7)
    dfy(2,3) = re_r(1)*y(4) + 3.0_dp*re_f(5)*y(8)
    dfy(2,4) = 2.0_dp*nd_atm*re_f(4)*y(4) + re_r(1)*y(3) + re_r(3)*y(1)
    dfy(2,5) = -3.0_dp*re_r(5)*y(2)**3
    dfy(2,6) = 0.0_dp
    dfy(2,7) = -re_f(3)*y(2)
    dfy(2,8) = 6.0_dp*re_f(6)*y(8) + 3.0_dp*re_f(9)*y(10) + 3.0_dp*re_f(5)*y(3)
    dfy(2,9) = -3.0_dp*re_r(6)*y(2)**3
    dfy(2,10) = 6.0_dp*re_f(8)*y(10) + 3.0_dp*re_f(9)*y(8)
    dfy(2,11) = -3.0_dp*re_r(8)*y(2)**3
    dfy(2,12) = -3.0_dp*re_r(9)*y(2)**3
    dfy(3,1) = re_f(1)*y(2)
    dfy(3,2) = 3.0_dp*re_r(5)*y(2)**2*y(5) + re_f(1)*y(1)
    dfy(3,3) = -re_r(7)*y(9) - re_r(10)*y(12) - re_r(1)*y(4) - re_f(5)*y(8)
    dfy(3,4) = -re_r(1)*y(3)
    dfy(3,5) = re_r(5)*y(2)**3 + re_f(7)*y(8) + re_f(10)*y(10)
    dfy(3,6) = 0.0_dp
    dfy(3,7) = 0.0_dp
    dfy(3,8) = re_f(7)*y(5) - re_f(5)*y(3)
    dfy(3,9) = -re_r(7)*y(3)
    dfy(3,10) = re_f(10)*y(5)
    dfy(3,11) = 0.0_dp
    dfy(3,12) = -re_r(10)*y(3)
    dfy(4,1) = re_f(1)*y(2) + re_f(2)*y(5) - re_r(3)*y(4)
    dfy(4,2) = 2.0_dp*nd_atm*re_r(4) + re_f(1)*y(1) + re_f(3)*y(7)
    dfy(4,3) = -re_r(1)*y(4)
    dfy(4,4) = -4.0_dp*nd_atm*re_f(4)*y(4) - re_r(1)*y(3) - &
      & re_r(2)*y(6) - re_r(3)*y(1)
    dfy(4,5) = re_f(2)*y(1)
    dfy(4,6) = -re_r(2)*y(4)
    dfy(4,7) = re_f(3)*y(2)
    dfy(4,8) = 0.0_dp
    dfy(4,9) = 0.0_dp
    dfy(4,10) = 0.0_dp
    dfy(4,11) = 0.0_dp
    dfy(4,12) = 0.0_dp
    dfy(5,1) = -re_f(2)*y(5)
    dfy(5,2) = -3.0_dp*re_r(5)*y(2)**2*y(5)
    dfy(5,3) = re_r(7)*y(9) + re_r(10)*y(12) + re_f(5)*y(8)
    dfy(5,4) = re_r(2)*y(6)
    dfy(5,5) = -re_r(5)*y(2)**3 - re_f(7)*y(8) - re_f(10)*y(10) - re_f(2)*y(1)
    dfy(5,6) = re_r(2)*y(4)
    dfy(5,7) = 0.0_dp
    dfy(5,8) = -re_f(7)*y(5) + re_f(5)*y(3)
    dfy(5,9) = re_r(7)*y(3)
    dfy(5,10) = -re_f(10)*y(5)
    dfy(5,11) = 0.0_dp
    dfy(5,12) = re_r(10)*y(3)
    dfy(6,1) = re_f(2)*y(5)
    dfy(6,2) = 0.0_dp
    dfy(6,3) = 0.0_dp
    dfy(6,4) = -re_r(2)*y(6)
    dfy(6,5) = re_f(2)*y(1)
    dfy(6,6) = -re_r(2)*y(4)
    dfy(6,7) = 0.0_dp
    dfy(6,8) = 0.0_dp
    dfy(6,9) = 0.0_dp
    dfy(6,10) = 0.0_dp
    dfy(6,11) = 0.0_dp
    dfy(6,12) = 0.0_dp
    dfy(7,1) = re_r(3)*y(4)
    dfy(7,2) = -re_f(3)*y(7)
    dfy(7,3) = 0.0_dp
    dfy(7,4) = re_r(3)*y(1)
    dfy(7,5) = 0.0_dp
    dfy(7,6) = 0.0_dp
    dfy(7,7) = -re_f(3)*y(2)
    dfy(7,8) = 0.0_dp
    dfy(7,9) = 0.0_dp
    dfy(7,10) = 0.0_dp
    dfy(7,11) = 0.0_dp
    dfy(7,12) = 0.0_dp
    dfy(8,1) = 0.0_dp
    dfy(8,2) = 3.0_dp*re_r(5)*y(2)**2*y(5) + 6.0_dp*re_r(6)*y(2)**2*y(9) + &
      & 3.0_dp*re_r(9)*y(12)*y(2)**2
    dfy(8,3) = re_r(7)*y(9) - re_f(5)*y(8)
    dfy(8,4) = 0.0_dp
    dfy(8,5) = re_r(5)*y(2)**3 - re_f(7)*y(8)
    dfy(8,6) = 0.0_dp
    dfy(8,7) = 0.0_dp
    dfy(8,8) = -4.0_dp*re_f(6)*y(8) - re_f(7)*y(5) - re_f(9)*y(10) - re_f(5)*y(3)
    dfy(8,9) = 2.0_dp*re_r(6)*y(2)**3 + re_r(7)*y(3)
    dfy(8,10) = -re_f(9)*y(8)
    dfy(8,11) = 0.0_dp
    dfy(8,12) = re_r(9)*y(2)**3
    dfy(9,1) = 0.0_dp
    dfy(9,2) = -3.0_dp*re_r(6)*y(2)**2*y(9)
    dfy(9,3) = -re_r(7)*y(9)
    dfy(9,4) = 0.0_dp
    dfy(9,5) = re_f(7)*y(8)
    dfy(9,6) = 0.0_dp
    dfy(9,7) = 0.0_dp
    dfy(9,8) = 2.0_dp*re_f(6)*y(8) + re_f(7)*y(5)
    dfy(9,9) = -re_r(6)*y(2)**3 - re_r(7)*y(3)
    dfy(9,10) = 0.0_dp
    dfy(9,11) = 0.0_dp
    dfy(9,12) = 0.0_dp
    dfy(10,1) = 0.0_dp
    dfy(10,2) = 6.0_dp*re_r(8)*y(11)*y(2)**2 + 3.0_dp*re_r(9)*y(12)*y(2)**2
    dfy(10,3) = re_r(10)*y(12)
    dfy(10,4) = 0.0_dp
    dfy(10,5) = -re_f(10)*y(10)
    dfy(10,6) = 0.0_dp
    dfy(10,7) = 0.0_dp
    dfy(10,8) = -re_f(9)*y(10)
    dfy(10,9) = 0.0_dp
    dfy(10,10) = -4.0_dp*re_f(8)*y(10) - re_f(9)*y(8) - re_f(10)*y(5)
    dfy(10,11) = 2.0_dp*re_r(8)*y(2)**3
    dfy(10,12) = re_r(9)*y(2)**3 + re_r(10)*y(3)
    dfy(11,1) = 0.0_dp
    dfy(11,2) = -3.0_dp*re_r(8)*y(11)*y(2)**2
    dfy(11,3) = 0.0_dp
    dfy(11,4) = 0.0_dp
    dfy(11,5) = 0.0_dp
    dfy(11,6) = 0.0_dp
    dfy(11,7) = 0.0_dp
    dfy(11,8) = 0.0_dp
    dfy(11,9) = 0.0_dp
    dfy(11,10) = 2.0_dp*re_f(8)*y(10)
    dfy(11,11) = -re_r(8)*y(2)**3
    dfy(11,12) = 0.0_dp
    dfy(12,1) = 0.0_dp
    dfy(12,2) = -3.0_dp*re_r(9)*y(12)*y(2)**2
    dfy(12,3) = -re_r(10)*y(12)
    dfy(12,4) = 0.0_dp
    dfy(12,5) = re_f(10)*y(10)
    dfy(12,6) = 0.0_dp
    dfy(12,7) = 0.0_dp
    dfy(12,8) = re_f(9)*y(10)
    dfy(12,9) = 0.0_dp
    dfy(12,10) = re_f(9)*y(8) + re_f(10)*y(5)
    dfy(12,11) = 0.0_dp
    dfy(12,12) = -re_r(9)*y(2)**3 - re_r(10)*y(3)

    !! Return y to VMR
    y(:) = y(:)/nd_atm

  end subroutine jac_NCHO

  subroutine jac_CHO(N, X, Y, ML, MU, DFY, NROWPD)
    implicit none
    integer, intent(in) :: N, ML, MU, NROWPD
    real(dp), intent(in) :: X
    real(dp), dimension(N), intent(inout) :: Y
    real(dp), dimension(NROWPD, N), intent(out) :: DFY

    !! Convert to real number density for Jacobian calculations
    y(:) = y(:) * nd_atm

    dfy(1,1) = -re_f(1)*y(2) - re_f(2)*y(5) - re_r(3)*y(4)
    dfy(1,2) = -re_f(1)*y(1) + re_f(3)*y(7)
    dfy(1,3) = re_r(1)*y(4)
    dfy(1,4) = re_r(1)*y(3) + re_r(2)*y(6) - re_r(3)*y(1)
    dfy(1,5) = -re_f(2)*y(1)
    dfy(1,6) = re_r(2)*y(4)
    dfy(1,7) = re_f(3)*y(2)
    dfy(1,8) = 0.0_dp
    dfy(1,9) = 0.0_dp
    dfy(2,1) = -re_f(1)*y(2) + re_r(3)*y(4)
    dfy(2,2) = -nd_atm*re_r(4) - 9.0_dp*re_r(5)*y(2)**2*y(5) - &
    & 9.0_dp*re_r(6)*y(2)**2*y(9) - re_f(1)*y(1) - re_f(3)*y(7)
    dfy(2,3) = re_r(1)*y(4) + 3.0_dp*re_f(5)*y(8)
    dfy(2,4) = 2.0_dp*nd_atm*re_f(4)*y(4) + re_r(1)*y(3) + re_r(3)*y(1)
    dfy(2,5) = -3.0_dp*re_r(5)*y(2)**3
    dfy(2,6) = 0.0_dp
    dfy(2,7) = -re_f(3)*y(2)
    dfy(2,8) = 6.0_dp*re_f(6)*y(8) + 3.0_dp*re_f(5)*y(3)
    dfy(2,9) = -3.0_dp*re_r(6)*y(2)**3
    dfy(3,1) = re_f(1)*y(2)
    dfy(3,2) = 3.0_dp*re_r(5)*y(2)**2*y(5) + re_f(1)*y(1)
    dfy(3,3) = -re_r(7)*y(9) - re_r(1)*y(4) - re_f(5)*y(8)
    dfy(3,4) = -re_r(1)*y(3)
    dfy(3,5) = re_r(5)*y(2)**3 + re_f(7)*y(8)
    dfy(3,6) = 0.0_dp
    dfy(3,7) = 0.0_dp
    dfy(3,8) = re_f(7)*y(5) - re_f(5)*y(3)
    dfy(3,9) = -re_r(7)*y(3)
    dfy(4,1) = re_f(1)*y(2) + re_f(2)*y(5) - re_r(3)*y(4)
    dfy(4,2) = 2.0_dp*nd_atm*re_r(4) + re_f(1)*y(1) + re_f(3)*y(7)
    dfy(4,3) = -re_r(1)*y(4)
    dfy(4,4) = -4.0_dp*nd_atm*re_f(4)*y(4) - re_r(1)*y(3) - re_r(2)*y(6) - re_r(3)*y(1)
    dfy(4,5) = re_f(2)*y(1)
    dfy(4,6) = -re_r(2)*y(4)
    dfy(4,7) = re_f(3)*y(2)
    dfy(4,8) = 0.0_dp
    dfy(4,9) = 0.0_dp
    dfy(5,1) = -re_f(2)*y(5)
    dfy(5,2) = -3.0_dp*re_r(5)*y(2)**2*y(5)
    dfy(5,3) = re_r(7)*y(9) + re_f(5)*y(8)
    dfy(5,4) = re_r(2)*y(6)
    dfy(5,5) = -re_r(5)*y(2)**3 - re_f(7)*y(8) - re_f(2)*y(1)
    dfy(5,6) = re_r(2)*y(4)
    dfy(5,7) = 0.0_dp
    dfy(5,8) = -re_f(7)*y(5) + re_f(5)*y(3)
    dfy(5,9) = re_r(7)*y(3)
    dfy(6,1) = re_f(2)*y(5)
    dfy(6,2) = 0.0_dp
    dfy(6,3) = 0.0_dp
    dfy(6,4) = -re_r(2)*y(6)
    dfy(6,5) = re_f(2)*y(1)
    dfy(6,6) = -re_r(2)*y(4)
    dfy(6,7) = 0.0_dp
    dfy(6,8) = 0.0_dp
    dfy(6,9) = 0.0_dp
    dfy(7,1) = re_r(3)*y(4)
    dfy(7,2) = -re_f(3)*y(7)
    dfy(7,3) = 0.0_dp
    dfy(7,4) = re_r(3)*y(1)
    dfy(7,5) = 0.0_dp
    dfy(7,6) = 0.0_dp
    dfy(7,7) = -re_f(3)*y(2)
    dfy(7,8) = 0.0_dp
    dfy(7,9) = 0.0_dp
    dfy(8,1) = 0.0_dp
    dfy(8,2) = 3.0_dp*re_r(5)*y(2)**2*y(5) + 6.0_dp*re_r(6)*y(2)**2*y(9)
    dfy(8,3) = re_r(7)*y(9) - re_f(5)*y(8)
    dfy(8,4) = 0.0_dp
    dfy(8,5) = re_r(5)*y(2)**3 - re_f(7)*y(8)
    dfy(8,6) = 0.0_dp
    dfy(8,7) = 0.0_dp
    dfy(8,8) = -4.0_dp*re_f(6)*y(8) - re_f(7)*y(5) - re_f(5)*y(3)
    dfy(8,9) = 2.0_dp*re_r(6)*y(2)**3 + re_r(7)*y(3)
    dfy(9,1) = 0.0_dp
    dfy(9,2) = -3.0_dp*re_r(6)*y(2)**2*y(9)
    dfy(9,3) = -re_r(7)*y(9)
    dfy(9,4) = 0.0_dp
    dfy(9,5) = re_f(7)*y(8)
    dfy(9,6) = 0.0_dp
    dfy(9,7) = 0.0_dp
    dfy(9,8) = 2.0_dp*re_f(6)*y(8) + re_f(7)*y(5)
    dfy(9,9) = -re_r(6)*y(2)**3 - re_r(7)*y(3)

    !! Return y to VMR
    y(:) = y(:)/nd_atm

  end subroutine jac_CHO

  subroutine jac_HO(N, X, Y, ML, MU, DFY, NROWPD)
    implicit none
    integer, intent(in) :: N, ML, MU, NROWPD
    real(dp), intent(in) :: X
    real(dp), dimension(N), intent(inout) :: Y
    real(dp), dimension(NROWPD, N), intent(out) :: DFY

    !! Convert to real number density for Jacobian calculations
    y(:) = y(:) * nd_atm

    dfy(1, 1) = -re_f(1)*y(2) - re_r(2)*y(4)
    dfy(1, 2) = -re_f(1)*y(1) + re_f(2)*y(5)
    dfy(1, 3) = re_r(1)*y(4)
    dfy(1, 4) = re_r(1)*y(3) - re_r(2)*y(1)
    dfy(1, 5) = re_f(2)*y(2)
    dfy(2, 1) = -re_f(1)*y(2) + re_r(2)*y(4)
    dfy(2, 2) = -nd_atm*re_r(3) - re_f(1)*y(1) - re_f(2)*y(5)
    dfy(2, 3) = re_r(1)*y(4)
    dfy(2, 4) = 2.0_dp*nd_atm*re_f(3)*y(4) + re_r(1)*y(3) + re_r(2)*y(1)
    dfy(2, 5) = -re_f(2)*y(2)
    dfy(3, 1) = re_f(1)*y(2)
    dfy(3, 2) = re_f(1)*y(1)
    dfy(3, 3) = -re_r(1)*y(4)
    dfy(3, 4) = -re_r(1)*y(3)
    dfy(3, 5) = 0.0_dp
    dfy(4, 1) = re_f(1)*y(2) - re_r(2)*y(4)
    dfy(4, 2) = 2.0_dp*nd_atm*re_r(3) + re_f(1)*y(1) + re_f(2)*y(5)
    dfy(4, 3) = -re_r(1)*y(4)
    dfy(4, 4) = -4.0_dp*nd_atm*re_f(3)*y(4) - re_r(1)*y(3) - re_r(2)*y(1)
    dfy(4, 5) = re_f(2)*y(2)
    dfy(5, 1) = re_r(2)*y(4)
    dfy(5, 2) = -re_f(2)*y(5)
    dfy(5, 3) = 0.0_dp
    dfy(5, 4) = re_r(2)*y(1)
    dfy(5, 5) = -re_f(2)*y(2)

    !! Return y to VMR
    y(:) = y(:)/nd_atm

  end subroutine jac_HO

end module mini_ch_i_dlsode
