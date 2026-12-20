module mini_ch_read_reac_list
  use mini_ch_precision
  use mini_ch_class
  implicit none

contains

  subroutine read_react_list(data_file, sp_file, net_dir, met)
    implicit none

    character(len=200), intent(in) :: data_file, sp_file, net_dir, met
    integer :: i, u, j, k, u2
    real(dp) :: sp_thresh ! photo threshold column (unused by this solver)

    !! Read in the reaction list
    open(newunit=u,file=trim(data_file),status='old',action='read',form='formatted')

    do i = 1, 7
      read(u,*)
    end do

    read(u,*) n_reac

    allocate(re(n_reac))

    do i = 1, n_reac
      re(i)%id = i
      read(u,*)
      read(u,*) re(i)%re_t, re(i)%Tmin, re(i)%Tmax
      if (re(i)%re_t == 2) then
        read(u,*) re(i)%n_re, re(i)%n_pr, re(i)%A, re(i)%B, re(i)%C
      else if (re(i)%re_t == 3) then
        read(u,*) re(i)%n_re, re(i)%n_pr, re(i)%A0, re(i)%B0, re(i)%C0, re(i)%Ainf, re(i)%Binf, re(i)%Cinf
      else if (re(i)%re_t == 4) then
        read(u,*) re(i)%n_re, re(i)%n_pr, re(i)%fname
      else
        error stop 'read_react_list: unsupported reaction type'
      end if

      allocate(re(i)%stoi_re(re(i)%n_re), re(i)%stoi_pr(re(i)%n_pr))
      read(u,*) (re(i)%stoi_re(j),j=1,re(i)%n_re), (re(i)%stoi_pr(k),k=1,re(i)%n_pr)
      ! The rate equations count each listed species once, so write a coefficient of 2
      ! by listing the species twice (e.g. CH4, CH4) with stoichiometric factors of 1.
      if (any(re(i)%stoi_re(:) /= 1) .or. any(re(i)%stoi_pr(:) /= 1)) then
        print*, 'Reaction ', i, ': list repeated species instead of stoichiometric factors /= 1'
        error stop 'read_react_list: stoichiometric factors must be 1'
      end if

      allocate(re(i)%c_re(re(i)%n_re),re(i)%c_pr(re(i)%n_pr))
      read(u,*) (re(i)%c_re(j),j=1,re(i)%n_re), (re(i)%c_pr(k),k=1,re(i)%n_pr)

      ! Read reaction rate table if from table
      if (re(i)%re_t == 4) then
        print*, 'Reading: ', trim(met)//'_'//trim(re(i)%fname)
        open(newunit=u2,file=trim(net_dir)//trim(met)//'_'//trim(re(i)%fname),status='old',action='read',form='formatted')
        read(u2,*)
        read(u2,*) re(i)%nT, re(i)%nP, re(i)%nkf
        allocate(re(i)%T(re(i)%nT), re(i)%P(re(i)%nP), re(i)%kf(re(i)%nT,re(i)%nP))
        allocate(re(i)%lT(re(i)%nT), re(i)%lP(re(i)%nP), re(i)%lkf(re(i)%nT,re(i)%nP))
        read(u2,*)
        read(u2,*) (re(i)%T(j), j = 1, re(i)%nT)
        re(i)%lT(:) = log10(re(i)%T(:))
        read(u2,*)
        read(u2,*) (re(i)%P(k), k = 1, re(i)%nP)
        ! Convert P from bar to dyne cm-2
        re(i)%P(:) = re(i)%P(:) * 1.0e6_dp
        re(i)%lP(:) = log10(re(i)%P(:))
        read(u2,*)
        do j = 1,  re(i)%nT
          do k = 1, re(i)%nP
            read(u2,*) re(i)%kf(j,k)
            re(i)%kf(j,k) = max(re(i)%kf(j,k),1.0e-199_dp)
          end do
        end do
        re(i)%lkf(:,:) = log10(re(i)%kf(:,:))
        close(u2)
      end if

      ! print*, (re(i)%T(j), j = 1, re(i)%nT)
      ! print*, (re(i)%P(k), k = 1, re(i)%nP)

      ! print*, re(i)%id, re(i)%re_t, re(i)%Tmin, re(i)%Tmax
      ! if (re(i)%re_t == 2) then
      !   print*, re(i)%n_re, re(i)%n_pr, re(i)%A, re(i)%B, re(i)%C
      ! else if (re(i)%re_t == 3) then
      !   print*, re(i)%n_re, re(i)%n_pr, re(i)%A0, re(i)%B0, re(i)%C0, re(i)%Ainf, re(i)%Binf, re(i)%Cinf
      ! else if (re(i)%re_t == 4) then
      !   print*, re(i)%n_re, re(i)%n_pr, re(i)%fname
      ! end if
      ! print*, (re(i)%stoi_re(j),j=1,re(i)%n_re), (re(i)%stoi_pr(k),k=1,re(i)%n_pr)
      ! print*, (re(i)%c_re(j),j=1,re(i)%n_re), ' -> ', (re(i)%c_pr(k),k=1,re(i)%n_pr)

      ! dmu = (sum of product stoichiometries) - (sum of reactant stoichiometries)
      re(i)%dmu = real(sum(re(i)%stoi_pr(:)) - sum(re(i)%stoi_re(:)),dp)

      !print*, i, re(i)%dmu

    end do

    close(u)

    !! Get the species list from the species input file
    open(newunit=u,file=trim(sp_file),status='old',action='read',form='formatted')
    do i = 1, 6
      read(u,*)
    end do
    read(u,*) n_sp
    read(u,*)

    allocate(g_sp(n_sp))

    do i = 1, n_sp
      g_sp(i)%id = i
      read(u,*) g_sp(i)%c, g_sp(i)%mw, sp_thresh, g_sp(i)%n_a
      allocate(g_sp(i)%a_l(g_sp(i)%n_a))
      read(u,*) g_sp(i)%a_l(:)
      allocate(g_sp(i)%a_h(g_sp(i)%n_a))
      read(u,*) g_sp(i)%a_h(:)
      ! print*, g_sp(i)%id, g_sp(i)%c, g_sp(i)%mw,  g_sp(i)%n_a
      ! print*, g_sp(i)%a_l(:)
      ! print*, g_sp(i)%a_h(:)
    end do

    close(u)

    !! For each reaction, we find the id number for each of the reacting species
    do i = 1, n_reac
      ! Allocate the gas index arrays
      allocate(re(i)%gi_re(re(i)%n_re), re(i)%gi_pr(re(i)%n_pr))
      ! Find the reactant index
      do k = 1, re(i)%n_re
        re(i)%gi_re(k) = 0
        do j = 1, n_sp
          if (g_sp(j)%c == re(i)%c_re(k)) then
            re(i)%gi_re(k) = j
            exit
          end if
        end do
        if (re(i)%gi_re(k) == 0) then
          print*, 'Reaction species not found in species file.'
          print*, 'Reaction: ', i, ' reactant: ', trim(re(i)%c_re(k))
          stop 1
        end if
      end do

      ! Find the product index
      do k = 1, re(i)%n_pr
        re(i)%gi_pr(k) = 0
        do j = 1, n_sp
          if (g_sp(j)%c == re(i)%c_pr(k)) then
            re(i)%gi_pr(k) = j
            exit
          end if
        end do
        if (re(i)%gi_pr(k) == 0) then
          print*, 'Reaction species not found in species file.'
          print*, 'Reaction: ', i, ' product: ', trim(re(i)%c_pr(k))
          stop 1
        end if
      end do

      ! print*, i, re(i)%c_re(:), re(i)%gi_re(:)
      ! print*, i, re(i)%c_pr(:), re(i)%gi_pr(:)
    end do

  end subroutine read_react_list

end module mini_ch_read_reac_list
