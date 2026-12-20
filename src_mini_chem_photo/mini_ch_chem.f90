module mini_ch_chem
  use mini_ch_precision
  use mini_ch_class
  implicit none

  public :: reaction_rates, reverse_reactions, check_con

contains

  subroutine reaction_rates(T, P, nd_atm, ilay)
    implicit none

    integer, intent(in) :: ilay
    real(dp), intent(in) :: T, P, nd_atm

    integer :: i, k, iP_lo, iP_hi, nPs, jP, iT_lo, iT_hi, nTs, jT
    real(dp) :: k0, kinf
    real(dp) :: lT, lP, T_tab, P_tab
    real(dp) :: kf
    real(dp), dimension(4) :: lkfa

    !! Calculate the forward and reverse rate coefficients for each reaction
    do i = 1, n_reac

      select case(re(i)%re_t)

      case(2)
        ! Two body reaction
        kf = re(i)%A * T**re(i)%B * exp(-re(i)%C/T)

      case(3)
        ! Three body reaction
        k0 = re(i)%A0 * T**re(i)%B0 * exp(-re(i)%C0/T)
        kinf = re(i)%Ainf * T**re(i)%Binf * exp(-re(i)%Cinf/T)

        kf = k0 / (1.0_dp + ((k0 * nd_atm)/kinf))

        !print*, i, k0, kinf
      case(4)

        T_tab = min(max(T, re(i)%T(1)), re(i)%T(re(i)%nT))
        P_tab = min(max(P, re(i)%P(1)), re(i)%P(re(i)%nP))

        lT = log10(T_tab)
        lP = log10(P_tab)

        ! Interpolate log10 of the net reaction forward rate from the table with
        ! monotone PCHIP: along log P at each T node of the stencil, then along log T
        call pchip_stencil(re(i)%lP(:), re(i)%nP, lP, iP_lo, nPs, jP)
        call pchip_stencil(re(i)%lT(:), re(i)%nT, lT, iT_lo, nTs, jT)
        iP_hi = iP_lo + nPs - 1
        iT_hi = iT_lo + nTs - 1

        do k = 1, nTs
          call pchip_interp(re(i)%lP(iP_lo:iP_hi), re(i)%lkf(iT_lo+k-1,iP_lo:iP_hi), nPs, jP, lP, lkfa(k))
        end do
        call pchip_interp(re(i)%lT(iT_lo:iT_hi), lkfa(1:nTs), nTs, jT, lT, kf)
        kf = 10.0_dp**kf

      case(5)

        if (all(a_flux(ilay,:) < 1e-30_dp)) then
          kf = 0.0_dp
        else
          ! Calculate photochemical dissociation rate given the actinic flux at each wavelength
          ! Use trapezium rule to integrate expression
          if (g_sp(re(i)%gi_re(1))%th_idx == 0) then
            kf = 0.0_dp
          else
            kf = trapz(wl_grid(1:g_sp(re(i)%gi_re(1))%th_idx), & 
              & a_flux(ilay,1:g_sp(re(i)%gi_re(1))%th_idx) * &
              & g_sp(re(i)%gi_re(1))%ph_dxsec(1:g_sp(re(i)%gi_re(1))%th_idx,re(i)%br_idx))
            !  kf = trapz(wl_grid(:), & 
            !    & a_flux(ilay,:) * &
            !    & g_sp(re(i)%gi_re(1))%ph_dxsec(:,re(i)%br_idx))
          end if
        end if

      case default

        print*, 'Invalid reaction type: ', i, re(i)%re_t
        error stop 'reaction_rates: unsupported reaction type'

      end select

      !! Forward rate; the reverse rate follows from detailed balance: k_r = k_f/Keq * (kb T/P0)**dmu
      re_f(i) = kf

      if (re(i)%re_t == 5) then
        ! Photodissociation is irreversible
        re_r(i) = 0.0_dp
      else 
        re_r(i) = re_f(i)/Keq(i) * ((kb * T)/P0)**(re(i)%dmu)
      end if

    end do

  end subroutine reaction_rates

  subroutine reverse_reactions(T)
    implicit none

    real(dp), intent(in) :: T

    integer :: i, j
    real(dp) :: Tn2, Tn1, lnT, T2, T3, T4, Tr
    real(dp), dimension(n_sp) :: H0, s0
    real(dp), dimension(n_reac) :: dH, ds

    Tr = T

    Tn2 = 1.0_dp/Tr**2
    Tn1 = 1.0_dp/Tr
    lnT = log(Tr)
    T2 = Tr**2
    T3 = Tr**3
    T4 = Tr**4

    !! First calculate H0 and s0 from the polynomials
    do i = 1, n_sp
      if (Tr <= 1000.0_dp) then
        H0(i) = -g_sp(i)%a_l(1)*Tn2 + g_sp(i)%a_l(2)*lnT*Tn1 + g_sp(i)%a_l(3) &
          & + g_sp(i)%a_l(4)*Tr/2.0_dp + g_sp(i)%a_l(5)*T2/3.0_dp + g_sp(i)%a_l(6)*T3/4.0_dp &
          & + g_sp(i)%a_l(7)*T4/5.0_dp + g_sp(i)%a_l(8)*Tn1
        s0(i) = -g_sp(i)%a_l(1)*Tn2/2.0_dp - g_sp(i)%a_l(2)*Tn1 + g_sp(i)%a_l(3)*lnT &
          & + g_sp(i)%a_l(4)*Tr + g_sp(i)%a_l(5)*T2/2.0_dp + g_sp(i)%a_l(6)*T3/3.0_dp &
          & + g_sp(i)%a_l(7)*T4/4.0_dp + g_sp(i)%a_l(9)
      else
        H0(i) = -g_sp(i)%a_h(1)*Tn2 + g_sp(i)%a_h(2)*lnT*Tn1 + g_sp(i)%a_h(3) &
          & + g_sp(i)%a_h(4)*Tr/2.0_dp + g_sp(i)%a_h(5)*T2/3.0_dp + g_sp(i)%a_h(6)*T3/4.0_dp &
          & + g_sp(i)%a_h(7)*T4/5.0_dp + g_sp(i)%a_h(8)*Tn1
        s0(i) = -g_sp(i)%a_h(1)*Tn2/2.0_dp - g_sp(i)%a_h(2)*Tn1 + g_sp(i)%a_h(3)*lnT &
          & + g_sp(i)%a_h(4)*Tr + g_sp(i)%a_h(5)*T2/2.0_dp + g_sp(i)%a_h(6)*T3/3.0_dp &
          & + g_sp(i)%a_h(7)*T4/4.0_dp + g_sp(i)%a_h(9)
      end if

      H0(i) = H0(i) * R*Tr
      s0(i) = s0(i) * R

    end do

    !! Second calculate the reverse reaction coefficient
    dH(:) = 0.0_dp
    ds(:) = 0.0_dp
    do i = 1, n_reac

      if (re(i)%re_t == 5) then
        Keq(i) = 0.0_dp
      else
        do j = 1, re(i)%n_re
          dH(i) = dH(i) - H0(re(i)%gi_re(j))
          ds(i) = ds(i) - s0(re(i)%gi_re(j))
        end do
        do j = 1, re(i)%n_pr
          dH(i) = dH(i) + H0(re(i)%gi_pr(j))
          ds(i) = ds(i) + s0(re(i)%gi_pr(j))
        end do

        Keq(i) = exp(-(dH(i) - Tr*ds(i))/(R*Tr))
      end if

    end do

  end subroutine reverse_reactions

  subroutine check_con(n_sp, n_kp, n_k, t_now, t_old, con)
    implicit none

    integer, intent(in) :: n_sp
    real(dp), dimension(n_sp), intent(in) :: n_kp, n_k
    real(dp), intent(in) :: t_now, t_old

    logical, intent(out) :: con

    integer :: n
    real(dp), dimension(n_sp) :: dn, eps
    real(dp) :: dt

    dt = t_now - t_old
    if (dt <= 0.0_dp) then
      con = .False.
      return
    end if

    do n = 1, n_sp
      dn(n) = abs(n_k(n) - n_kp(n))/n_k(n)
      eps(n) = dn(n)/dt
      if ((dn(n) > del_con) .and. (eps(n) > eps_con)) then
        con = .False.
        return
      end if
    end do

    con = .True.
    !print*, 'converged'
    !print*, t_now, t_old, dt, con, eps(:), dn(:)

  end subroutine check_con

end module mini_ch_chem
