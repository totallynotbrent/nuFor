! nuforpg2dmpi.f90 — c-bound mpi entry for the plain perfect-gas planar
! lane: the perfect-gas heun march over this rank's slab.
!
! this mirrors nuforpg2tmpi's pack/halo/march/unpack shape, but the march
! kernel is the plain perfect-gas one; boundary code 5 (reservoir inflow)
! is evaluated inside the stage kernel from the local edge pressure.
module nuforpg2dmpi
  use iso_c_binding, only: c_int, c_double
  use iso_fortran_env, only: real64
  use nuforhalos, only: g_decomp, halo_exchange_cons, halo_exchange_mask, &
                       halo_exchange_nt, halo_exchange_plane
  use nufor_mpi, only: global_max, global_min
  use nuforpg2d, only: pg2d_smax, pg2d_stage, pg2d_step_rk2
  use nuforvisc, only: lam_mu_slab, viscous_add_slab2
  use nufoorturb, only: SIGMA_SA, eddy_mu_t_slab, sa_transport_slab
  implicit none
  integer, parameter :: RP = real64

contains

  ! one perfect-gas mpi step: the heun march over this rank's slab.
  subroutine nfor_mpi_step_pg(rho, mx, my, e, nloc, nx_l, ny_, &
                              dx, dy, gamma, cfl, dt_cap, &
                              bc_w, bc_e, bc_s, bc_n, bc_vals, solid, &
                              rho2, mx2, my2, e2, dt_out, ierr) &
      bind(c, name="nfor_mpi_step_pg")
    integer(c_int), value, intent(in) :: nloc, nx_l, ny_
    real(c_double), intent(in) :: rho(nloc), mx(nloc), my(nloc), e(nloc)
    real(c_double), value, intent(in) :: dx, dy, gamma, cfl, dt_cap
    integer(c_int), value, intent(in) :: bc_w, bc_e, bc_s, bc_n
    real(c_double), intent(in) :: bc_vals(5, 4)
    integer(c_int), intent(in) :: solid(nloc)   ! 0/1
    real(c_double), intent(out) :: rho2(nloc), mx2(nloc), my2(nloc), e2(nloc)
    real(c_double), intent(out) :: dt_out
    integer(c_int), intent(out) :: ierr
    logical :: sl(nx_l+4, ny_)
    real(RP) :: rf(nx_l+4, ny_), mf(nx_l+4, ny_), myf(nx_l+4, ny_), ef(nx_l+4, ny_)
    real(RP) :: r2(nx_l+4, ny_), m2(nx_l+4, ny_), my2f(nx_l+4, ny_), e2f(nx_l+4, ny_)
    real(RP) :: dt
    integer :: j, i

    ierr = 0
    do j = 1, ny_
      do i = 1, nx_l
        rf(i+2,j) = rho((j-1)*nx_l + i)
        mf(i+2,j) = mx((j-1)*nx_l + i)
        myf(i+2,j) = my((j-1)*nx_l + i)
        ef(i+2,j) = e((j-1)*nx_l + i)
        sl(i+2,j) = solid((j-1)*nx_l + i) == 1
      end do
      rf(1,j) = rf(3,j); rf(2,j) = rf(3,j)
      rf(nx_l+3,j) = rf(nx_l+2,j); rf(nx_l+4,j) = rf(nx_l+2,j)
      mf(1,j) = mf(3,j); mf(2,j) = mf(3,j)
      mf(nx_l+3,j) = mf(nx_l+2,j); mf(nx_l+4,j) = mf(nx_l+2,j)
      myf(1,j) = myf(3,j); myf(2,j) = myf(3,j)
      myf(nx_l+3,j) = myf(nx_l+2,j); myf(nx_l+4,j) = myf(nx_l+2,j)
      ef(1,j) = ef(3,j); ef(2,j) = ef(3,j)
      ef(nx_l+3,j) = ef(nx_l+2,j); ef(nx_l+4,j) = ef(nx_l+2,j)
      sl(1,j) = .false.; sl(2,j) = .false.
      sl(nx_l+3,j) = .false.; sl(nx_l+4,j) = .false.
    end do
    call halo_exchange_cons(rf, mf, myf, ef, nx_l, ny_)
    call halo_exchange_mask(sl, nx_l, ny_)

    call pg2d_step_rk2(rf, mf, myf, ef, nx_l, ny_, &
                       dx, dy, gamma, cfl, dt_cap, g_decomp, &
                       bc_w, bc_e, bc_s, bc_n, bc_vals, sl, &
                       r2, m2, my2f, e2f, dt)
    dt_out = dt

    do j = 1, ny_
      do i = 1, nx_l
        rho2((j-1)*nx_l + i) = r2(i+2,j)
        mx2((j-1)*nx_l + i)  = m2(i+2,j)
        my2((j-1)*nx_l + i)  = my2f(i+2,j)
        e2((j-1)*nx_l + i)   = e2f(i+2,j)
      end do
    end do
  end subroutine nfor_mpi_step_pg

  ! one perfect-gas viscous mpi step: the euler/viscous heun march over
  ! this rank's slab. viscosity is evaluated once at step entry and
  ! reused by both stages, matching advance2d_model_visc_rk2.
  subroutine nfor_mpi_step_pg_visc(rho, mx, my, e, nloc, nx_l, ny_, &
                                  dx, dy, gamma, cfl, dt_cap, &
                                  bc_w, bc_e, bc_s, bc_n, bc_vals, solid, &
                                  mu0, t0_ref, s_par, pr, tw, &
                                  rho2, mx2, my2, e2, dt_out, ierr) &
      bind(c, name="nfor_mpi_step_pg_visc")
    integer(c_int), value, intent(in) :: nloc, nx_l, ny_
    real(c_double), intent(in) :: rho(nloc), mx(nloc), my(nloc), e(nloc)
    real(c_double), value, intent(in) :: dx, dy, gamma, cfl, dt_cap
    integer(c_int), value, intent(in) :: bc_w, bc_e, bc_s, bc_n
    real(c_double), intent(in) :: bc_vals(5, 4)
    integer(c_int), intent(in) :: solid(nloc)
    real(c_double), value, intent(in) :: mu0, t0_ref, s_par, pr, tw
    real(c_double), intent(out) :: rho2(nloc), mx2(nloc), my2(nloc), e2(nloc)
    real(c_double), intent(out) :: dt_out
    integer(c_int), intent(out) :: ierr
    logical :: sl(nx_l+4, ny_)
    real(RP) :: rin(nx_l+4, ny_), min_(nx_l+4, ny_), myin(nx_l+4, ny_), ein(nx_l+4, ny_)
    real(RP) :: r1(nx_l+4, ny_), m1(nx_l+4, ny_), my1(nx_l+4, ny_), e1(nx_l+4, ny_)
    real(RP) :: r2(nx_l+4, ny_), m2(nx_l+4, ny_), my2_(nx_l+4, ny_), e2_(nx_l+4, ny_)
    real(RP) :: mu_c(nx_l+4, ny_)
    real(RP) :: dt1, dt2, dt, smax, nu_local, nu_max, dt_visc
    real(RP) :: rr
    integer :: j, i

    ierr = 0
    do j = 1, ny_
      do i = 1, nx_l
        rin(i+2,j) = rho((j-1)*nx_l + i)
        min_(i+2,j) = mx((j-1)*nx_l + i)
        myin(i+2,j) = my((j-1)*nx_l + i)
        ein(i+2,j) = e((j-1)*nx_l + i)
        sl(i+2,j) = solid((j-1)*nx_l + i) == 1
      end do
      rin(1,j) = rin(3,j); rin(2,j) = rin(3,j)
      rin(nx_l+3,j) = rin(nx_l+2,j); rin(nx_l+4,j) = rin(nx_l+2,j)
      min_(1,j) = min_(3,j); min_(2,j) = min_(3,j)
      min_(nx_l+3,j) = min_(nx_l+2,j); min_(nx_l+4,j) = min_(nx_l+2,j)
      myin(1,j) = myin(3,j); myin(2,j) = myin(3,j)
      myin(nx_l+3,j) = myin(nx_l+2,j); myin(nx_l+4,j) = myin(nx_l+2,j)
      ein(1,j) = ein(3,j); ein(2,j) = ein(3,j)
      ein(nx_l+3,j) = ein(nx_l+2,j); ein(nx_l+4,j) = ein(nx_l+2,j)
      sl(1,j) = .false.; sl(2,j) = .false.
      sl(nx_l+3,j) = .false.; sl(nx_l+4,j) = .false.
    end do
    call halo_exchange_cons(rin, min_, myin, ein, nx_l, ny_)
    call halo_exchange_mask(sl, nx_l, ny_)

    ! molecular viscosity and the explicit diffusion cap come from the
    ! step-entry state. the perfect-gas closure uses p/(rho*r), and the
    ! cap is the global maximum of mu/rho over the same cells.
    call lam_mu_slab(rin, min_, myin, ein, nx_l, ny_, mu0, t0_ref, s_par, 1, gamma, mu_c)
    call halo_exchange_plane(mu_c, nx_l, ny_)
    nu_local = 0.0_RP
    do j = 1, ny_
      do i = 3, nx_l+2
        rr = max(rin(i,j), 1.0e-6_RP)
        nu_local = max(nu_local, mu_c(i,j) / rr)
      end do
    end do
    call global_max(nu_local, nu_max, g_decomp)
    dt_visc = 0.25_RP * min(dx, dy)**2 / max(nu_max, 1.0e-12_RP)

    ! stage 1: forward euler, then the viscous half-step.
    call pg2d_smax(rin, min_, myin, ein, nx_l, ny_, gamma, g_decomp, sl, smax)
    dt1 = min(cfl * min(dx, dy) / max(smax, 1.0e-12_RP), dt_cap, dt_visc)
    call pg2d_stage(rin, min_, myin, ein, nx_l, ny_, &
                    dx, dy, gamma, dt1, g_decomp, &
                    bc_w, bc_e, bc_s, bc_n, bc_vals, sl, &
                    r1, m1, my1, e1)
    call halo_exchange_cons(r1, m1, my1, e1, nx_l, ny_)
    call reseed_pg_edge_ghosts(r1, nx_l, ny_)
    call reseed_pg_edge_ghosts(m1, nx_l, ny_)
    call reseed_pg_edge_ghosts(my1, nx_l, ny_)
    call reseed_pg_edge_ghosts(e1, nx_l, ny_)
    call viscous_add_slab2(r1, m1, my1, e1, nx_l, ny_, dx, dy, dt1, &
                           mu_c, mu_c, .false., mu0, t0_ref, s_par, &
                           pr, pr, tw, gamma, 287.05_RP, 1, bc_s, bc_n, &
                           g_decomp%west_domain_edge, g_decomp%east_domain_edge, &
                           sl, g_decomp%nranks)
    call restore_pg_solids(r1, m1, my1, e1, rin, min_, myin, ein, sl, nx_l, ny_)
    call halo_exchange_cons(r1, m1, my1, e1, nx_l, ny_)
    call reseed_pg_edge_ghosts(r1, nx_l, ny_)
    call reseed_pg_edge_ghosts(m1, nx_l, ny_)
    call reseed_pg_edge_ghosts(my1, nx_l, ny_)
    call reseed_pg_edge_ghosts(e1, nx_l, ny_)

    ! stage 2: forward euler and viscous addition from the stage-1 state.
    call pg2d_smax(r1, m1, my1, e1, nx_l, ny_, gamma, g_decomp, sl, smax)
    dt2 = min(cfl * min(dx, dy) / max(smax, 1.0e-12_RP), dt_cap, dt_visc)
    call pg2d_stage(r1, m1, my1, e1, nx_l, ny_, &
                    dx, dy, gamma, dt2, g_decomp, &
                    bc_w, bc_e, bc_s, bc_n, bc_vals, sl, &
                    r2, m2, my2_, e2_)
    call halo_exchange_cons(r2, m2, my2_, e2_, nx_l, ny_)
    call reseed_pg_edge_ghosts(r2, nx_l, ny_)
    call reseed_pg_edge_ghosts(m2, nx_l, ny_)
    call reseed_pg_edge_ghosts(my2_, nx_l, ny_)
    call reseed_pg_edge_ghosts(e2_, nx_l, ny_)
    call viscous_add_slab2(r2, m2, my2_, e2_, nx_l, ny_, dx, dy, dt2, &
                           mu_c, mu_c, .false., mu0, t0_ref, s_par, &
                           pr, pr, tw, gamma, 287.05_RP, 1, bc_s, bc_n, &
                           g_decomp%west_domain_edge, g_decomp%east_domain_edge, &
                           sl, g_decomp%nranks)
    call restore_pg_solids(r2, m2, my2_, e2_, rin, min_, myin, ein, sl, nx_l, ny_)

    do j = 1, ny_
      do i = 1, nx_l
        rho2((j-1)*nx_l + i) = 0.5_RP * (rin(i+2,j) + r2(i+2,j))
        mx2((j-1)*nx_l + i) = 0.5_RP * (min_(i+2,j) + m2(i+2,j))
        my2((j-1)*nx_l + i) = 0.5_RP * (myin(i+2,j) + my2_(i+2,j))
        e2((j-1)*nx_l + i) = 0.5_RP * (ein(i+2,j) + e2_(i+2,j))
      end do
    end do
    dt = dt1
    dt_out = dt
  end subroutine nfor_mpi_step_pg_visc

  ! restore solid scaffolding after a viscous sub-step. the serial
  ! oracle freezes solid cells after each stage.
  subroutine restore_pg_solids(rho, mx, my, e, rho0, mx0, my0, e0, solid, nx_l, ny_)
    integer, intent(in) :: nx_l, ny_
    real(RP), intent(inout) :: rho(nx_l+4, ny_), mx(nx_l+4, ny_), &
                              my(nx_l+4, ny_), e(nx_l+4, ny_)
    real(RP), intent(in) :: rho0(nx_l+4, ny_), mx0(nx_l+4, ny_), &
                            my0(nx_l+4, ny_), e0(nx_l+4, ny_)
    logical, intent(in) :: solid(nx_l+4, ny_)
    integer :: j, i
    do j = 1, ny_
      do i = 3, nx_l+2
        if (solid(i,j)) then
          rho(i,j) = rho0(i,j)
          mx(i,j) = 0.0_RP
          my(i,j) = 0.0_RP
          e(i,j) = e0(i,j)
        end if
      end do
    end do
  end subroutine restore_pg_solids

  ! refresh domain-edge ghost columns from the current edge cells.
  subroutine reseed_pg_edge_ghosts(f, nx_l, ny_)
    integer, intent(in) :: nx_l, ny_
    real(RP), intent(inout) :: f(nx_l+4, ny_)
    integer :: j
    if (g_decomp%west_domain_edge) then
      do j = 1, ny_
        f(1,j) = f(3,j)
        f(2,j) = f(3,j)
      end do
    end if
    if (g_decomp%east_domain_edge) then
      do j = 1, ny_
        f(nx_l+3,j) = f(nx_l+2,j)
        f(nx_l+4,j) = f(nx_l+2,j)
      end do
    end if
  end subroutine reseed_pg_edge_ghosts



  ! one coupled heun step of the perfect-gas sa rans lane on this rank's
  ! slab, mirroring advance2d_sa_model_rk2 op for op with the perfect-gas
  ! closure. stage k: euler (pg2d_stage) -> halo -> eddy mu_t from the
  ! stage-entry nu_tilde at the post-euler rho -> viscous_add_slab2 with
  ! the sutherland mu_cells -> halo -> sa transport with dt_k. stage 2
  ! re-evaluates everything at the stage-1 output. heun average closes
  ! the state and nu_tilde together.
  !
  ! the eddy viscosity and the sa transport closure use the constant mu0,
  ! matching the rust oracle's eddy_viscosity and advance_turb, which pair
  ! nu_tilde with mu0/rho rather than a per-cell sutherland value. only the
  ! viscous add takes the per-cell sutherland mu.
  subroutine nfor_mpi_step_pg_sa(rho, mx, my, e, nt, d_slab, nloc, nx_l, ny_, &
                                  dx, dy, gamma, cfl, dt_cap, &
                                  bc_w, bc_e, bc_s, bc_n, bc_vals, solid, &
                                  mu0, t0_ref, s_par, pr, pr_t, tw, nt_inf, &
                                  rho2, mx2, my2, e2, nt2, dt_out, ierr) &
      bind(c, name="nfor_mpi_step_pg_sa")
    integer(c_int), value, intent(in) :: nloc, nx_l, ny_
    real(c_double), intent(in) :: rho(nloc), mx(nloc), my(nloc), e(nloc), nt(nloc)
    real(c_double), intent(in) :: d_slab(nloc)
    real(c_double), value, intent(in) :: dx, dy, gamma, cfl, dt_cap
    integer(c_int), value, intent(in) :: bc_w, bc_e, bc_s, bc_n
    real(c_double), intent(in) :: bc_vals(5, 4)
    integer(c_int), intent(in) :: solid(nloc)
    real(c_double), value, intent(in) :: mu0, t0_ref, s_par, pr, pr_t, tw, nt_inf
    real(c_double), intent(out) :: rho2(nloc), mx2(nloc), my2(nloc), e2(nloc), nt2(nloc)
    real(c_double), intent(out) :: dt_out
    integer(c_int), intent(out) :: ierr
    logical :: sl(nx_l+4, ny_)
    real(RP) :: rin(nx_l+4, ny_), min_(nx_l+4, ny_), myin(nx_l+4, ny_), ein(nx_l+4, ny_)
    real(RP) :: ntin(nx_l+4, ny_)
    real(RP) :: r1(nx_l+4, ny_), m1(nx_l+4, ny_), my1(nx_l+4, ny_), e1(nx_l+4, ny_)
    real(RP) :: r2(nx_l+4, ny_), m2(nx_l+4, ny_), my2_(nx_l+4, ny_), e2_(nx_l+4, ny_)
    real(RP) :: nt1(nx_l+4, ny_), nt2_(nx_l+4, ny_)
    real(RP) :: mu_c(nx_l+4, ny_), mu_t1(nx_l+4, ny_), mu_t2(nx_l+4, ny_)
    real(RP), allocatable :: us(:,:), vs(:,:)
    real(RP) :: dslab(nx_l, ny_)
    real(RP) :: dt1, dt2, dt, smax
    real(RP) :: rho_min_l, rho_min_g, nt_max_l, nt_max_g, dt_sa, dt_cap_sa
    real(RP) :: uu, vv, pp
    integer :: j, i

    ierr = 0
    allocate(us(nx_l+4, ny_), vs(nx_l+4, ny_))

    ! slab carve: conserved state, nu_tilde, wall distance
    do j = 1, ny_
      do i = 1, nx_l
        dslab(i,j) = d_slab((j-1)*nx_l + i)
        rin(i+2,j) = rho((j-1)*nx_l + i)
        min_(i+2,j) = mx((j-1)*nx_l + i)
        myin(i+2,j) = my((j-1)*nx_l + i)
        ein(i+2,j) = e((j-1)*nx_l + i)
        ntin(i+2,j) = nt((j-1)*nx_l + i)
        sl(i+2,j) = solid((j-1)*nx_l + i) == 1
      end do
      rin(1,j) = rin(3,j); rin(2,j) = rin(3,j)
      rin(nx_l+3,j) = rin(nx_l+2,j); rin(nx_l+4,j) = rin(nx_l+2,j)
      min_(1,j) = min_(3,j); min_(2,j) = min_(3,j)
      min_(nx_l+3,j) = min_(nx_l+2,j); min_(nx_l+4,j) = min_(nx_l+2,j)
      myin(1,j) = myin(3,j); myin(2,j) = myin(3,j)
      myin(nx_l+3,j) = myin(nx_l+2,j); myin(nx_l+4,j) = myin(nx_l+2,j)
      ein(1,j) = ein(3,j); ein(2,j) = ein(3,j)
      ein(nx_l+3,j) = ein(nx_l+2,j); ein(nx_l+4,j) = ein(nx_l+2,j)
      ntin(1,j) = ntin(3,j); ntin(2,j) = ntin(3,j)
      ntin(nx_l+3,j) = ntin(nx_l+2,j); ntin(nx_l+4,j) = ntin(nx_l+2,j)
      sl(1,j) = .false.; sl(2,j) = .false.
      sl(nx_l+3,j) = .false.; sl(nx_l+4,j) = .false.
    end do
    call halo_exchange_cons(rin, min_, myin, ein, nx_l, ny_)
    call halo_exchange_nt(ntin, nx_l, ny_)
    call halo_exchange_mask(sl, nx_l, ny_)

    ! the sa diffusivity dt cap: rust's rho_min over the whole field
    ! floored at 1e-6, nt_max over the whole field floored at
    ! nu_tilde_inf, and nu_sa = mu/rho_min + nt_max, reduced across ranks.
    rho_min_l = max(minval(rin(3:nx_l+2, 1:ny_)), 1.0e-6_RP)
    nt_max_l = maxval(ntin(3:nx_l+2, 1:ny_))
    call global_min(rho_min_l, rho_min_g, g_decomp)
    call global_max(nt_max_l, nt_max_g, g_decomp)
    nt_max_g = max(nt_max_g, nt_inf)
    dt_sa = 0.25_RP * min(dx, dy)**2 * SIGMA_SA / (mu0 / rho_min_g + nt_max_g)
    dt_cap_sa = min(dt_cap, dt_sa)

    ! ---- stage 1 ----
    ! the sutherland molecular viscosity at the step-entry state, on the
    ! perfect-gas temperature p/(rho R).
    do j = 1, ny_
      do i = 1, nx_l+4
        uu = min_(i,j) / max(rin(i,j), 1.0e-12_RP)
        vv = myin(i,j) / max(rin(i,j), 1.0e-12_RP)
        pp = (gamma - 1.0_RP) * (ein(i,j) &
             - 0.5_RP * (min_(i,j)**2 + myin(i,j)**2) / max(rin(i,j), 1.0e-12_RP))
        mu_c(i,j) = mu0 * (max(pp / (max(rin(i,j), 1.0e-12_RP) * 287.05_RP), 1.0_RP) &
             / t0_ref)**1.5_RP * (t0_ref + s_par) &
             / (max(pp / (max(rin(i,j), 1.0e-12_RP) * 287.05_RP), 1.0_RP) + s_par)
      end do
    end do
    call pg2d_smax(rin, min_, myin, ein, nx_l, ny_, gamma, g_decomp, sl, smax)
    dt1 = min(cfl * min(dx, dy) / max(smax, 1.0e-12_RP), dt_cap_sa)
    call pg2d_stage(rin, min_, myin, ein, nx_l, ny_, &
                    dx, dy, gamma, dt1, g_decomp, &
                    bc_w, bc_e, bc_s, bc_n, bc_vals, sl, &
                    r1, m1, my1, e1)
    call halo_exchange_cons(r1, m1, my1, e1, nx_l, ny_)
    call reseed_pg_edge_ghosts(r1, nx_l, ny_)
    call reseed_pg_edge_ghosts(m1, nx_l, ny_)
    call reseed_pg_edge_ghosts(my1, nx_l, ny_)
    call reseed_pg_edge_ghosts(e1, nx_l, ny_)
    ! the solid interior goes back to its step-entry state before the
    ! eddy viscosity is formed. rust restores the solids inside its
    ! euler stage, so the eddy viscosity there reads the restored
    ! density; without this the two sides form mu_t from different
    ! solid-cell densities.
    call restore_pg_solids(r1, m1, my1, e1, rin, min_, myin, ein, sl, nx_l, ny_)
    ! the eddy viscosity uses the constant mu0, matching rust's
    ! eddy_viscosity(rho, nu_tilde, sa.mu / rho).
    call eddy_mu_t_slab(ntin, r1, mu0, mu_c, nx_l, ny_, 0, mu_t1)
    call halo_exchange_plane(mu_c, nx_l, ny_)
    call viscous_add_slab2(r1, m1, my1, e1, nx_l, ny_, dx, dy, dt1, &
                           mu_c, mu_t1, .true., mu0, t0_ref, s_par, &
                           pr, pr_t, tw, gamma, 287.05_RP, 1, bc_s, bc_n, &
                           g_decomp%west_domain_edge, g_decomp%east_domain_edge, &
                           sl, g_decomp%nranks)
    ! the solid interior goes back to its step-entry state before the
    ! halo exchange, so the ghost columns a neighbour reads carry the
    ! same restored values the interior cells hold. restoring after the
    ! exchange would leave the ghosts carrying the pre-restore state and
    ! the seam would see two different solid states.
    call restore_pg_solids(r1, m1, my1, e1, rin, min_, myin, ein, sl, nx_l, ny_)
    call halo_exchange_cons(r1, m1, my1, e1, nx_l, ny_)
    call reseed_pg_edge_ghosts(r1, nx_l, ny_)
    call reseed_pg_edge_ghosts(m1, nx_l, ny_)
    call reseed_pg_edge_ghosts(my1, nx_l, ny_)
    call reseed_pg_edge_ghosts(e1, nx_l, ny_)
    ! transport on the post-viscous state (ntin -> nt1)
    do j = 1, ny_
      do i = 1, nx_l+4
        us(i,j) = m1(i,j) / max(r1(i,j), 1.0e-12_RP)
        vs(i,j) = my1(i,j) / max(r1(i,j), 1.0e-12_RP)
      end do
    end do
    nt1 = ntin
    call sa_transport_slab(nt1, r1, us, vs, dslab, nx_l, ny_, dx, dy, dt1, &
                           mu0, mu_c, bc_s, bc_n, 0)
    call halo_exchange_nt(nt1, nx_l, ny_)
    call reseed_pg_edge_ghosts(nt1, nx_l, ny_)

    ! ---- stage 2, re-evaluated at the stage-1 state ----
    do j = 1, ny_
      do i = 1, nx_l+4
        uu = m1(i,j) / max(r1(i,j), 1.0e-12_RP)
        vv = my1(i,j) / max(r1(i,j), 1.0e-12_RP)
        pp = (gamma - 1.0_RP) * (e1(i,j) &
             - 0.5_RP * (m1(i,j)**2 + my1(i,j)**2) / max(r1(i,j), 1.0e-12_RP))
        mu_c(i,j) = mu0 * (max(pp / (max(r1(i,j), 1.0e-12_RP) * 287.05_RP), 1.0_RP) &
             / t0_ref)**1.5_RP * (t0_ref + s_par) &
             / (max(pp / (max(r1(i,j), 1.0e-12_RP) * 287.05_RP), 1.0_RP) + s_par)
      end do
    end do
    call pg2d_smax(r1, m1, my1, e1, nx_l, ny_, gamma, g_decomp, sl, smax)
    dt2 = min(cfl * min(dx, dy) / max(smax, 1.0e-12_RP), dt_cap_sa)
    call pg2d_stage(r1, m1, my1, e1, nx_l, ny_, &
                    dx, dy, gamma, dt2, g_decomp, &
                    bc_w, bc_e, bc_s, bc_n, bc_vals, sl, &
                    r2, m2, my2_, e2_)
    call halo_exchange_cons(r2, m2, my2_, e2_, nx_l, ny_)
    call reseed_pg_edge_ghosts(r2, nx_l, ny_)
    call reseed_pg_edge_ghosts(m2, nx_l, ny_)
    call reseed_pg_edge_ghosts(my2_, nx_l, ny_)
    call reseed_pg_edge_ghosts(e2_, nx_l, ny_)
    ! the solid interior goes back to its stage-entry state before the
    ! eddy viscosity is formed, matching the stage-1 ordering.
    call restore_pg_solids(r2, m2, my2_, e2_, r1, m1, my1, e1, sl, nx_l, ny_)
    ! stage-2 eddy viscosity: rust's mu_t2 = mu_t_of(&t1.nu_tilde, &s1.rho)
    ! runs AFTER the stage-2 euler mutated s1, so the rho field is the
    ! post-euler r2 and the nu_tilde field is the stage-1 transported nt1.
    call eddy_mu_t_slab(nt1, r2, mu0, mu_c, nx_l, ny_, 0, mu_t2)
    call halo_exchange_plane(mu_c, nx_l, ny_)
    call viscous_add_slab2(r2, m2, my2_, e2_, nx_l, ny_, dx, dy, dt2, &
                           mu_c, mu_t2, .true., mu0, t0_ref, s_par, &
                           pr, pr_t, tw, gamma, 287.05_RP, 1, bc_s, bc_n, &
                           g_decomp%west_domain_edge, g_decomp%east_domain_edge, &
                           sl, g_decomp%nranks)
    call restore_pg_solids(r2, m2, my2_, e2_, r1, m1, my1, e1, sl, nx_l, ny_)
    call halo_exchange_cons(r2, m2, my2_, e2_, nx_l, ny_)
    call reseed_pg_edge_ghosts(r2, nx_l, ny_)
    call reseed_pg_edge_ghosts(m2, nx_l, ny_)
    call reseed_pg_edge_ghosts(my2_, nx_l, ny_)
    call reseed_pg_edge_ghosts(e2_, nx_l, ny_)
    do j = 1, ny_
      do i = 1, nx_l+4
        us(i,j) = m2(i,j) / max(r2(i,j), 1.0e-12_RP)
        vs(i,j) = my2_(i,j) / max(r2(i,j), 1.0e-12_RP)
      end do
    end do
    nt2_ = nt1
    call sa_transport_slab(nt2_, r2, us, vs, dslab, nx_l, ny_, dx, dy, dt2, &
                           mu0, mu_c, bc_s, bc_n, 0)
    call reseed_pg_edge_ghosts(nt2_, nx_l, ny_)
    call halo_exchange_nt(nt2_, nx_l, ny_)

    ! ---- heun average of the entry state and the twice-advanced state ----
    dt = dt1
    do j = 1, ny_
      do i = 1, nx_l
        rho2((j-1)*nx_l + i) = 0.5_RP * (rin(i+2,j) + r2(i+2,j))
        mx2((j-1)*nx_l + i) = 0.5_RP * (min_(i+2,j) + m2(i+2,j))
        my2((j-1)*nx_l + i) = 0.5_RP * (myin(i+2,j) + my2_(i+2,j))
        e2((j-1)*nx_l + i) = 0.5_RP * (ein(i+2,j) + e2_(i+2,j))
        nt2((j-1)*nx_l + i) = 0.5_RP * (ntin(i+2,j) + nt2_(i+2,j))
      end do
    end do
    dt_out = dt
    deallocate(us, vs)
  end subroutine nfor_mpi_step_pg_sa
end module nuforpg2dmpi
