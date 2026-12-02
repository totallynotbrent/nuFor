//! the production planar parallel contract: every planar march produces
//! exactly the serial bits at any thread count.
//!
//! the gates here run the lanes the cli actually calls: the model-aware
//! euler march, the laminar viscous march, the sa coupled march, and the
//! body-masked march. the sharded kernels evaluate their stencils in
//! parallel and apply the results in canonical order, so the thread count
//! changes the schedule and nothing else.

use nufor_core::{
    advance2d_model_rk2, advance2d_model_visc_rk2, advance2d_sa_model_rk2, grid2d, Bc2d,
    Boundaries2d, ConservedState2d, SaParams, ThermoModel, TurbState,
};
use nufor_core::{prim_to_cons2d, wall_distance2d};

const THREAD_COUNTS: [usize; 4] = [1, 2, 4, 8];

/// assert two conserved states agree bit for bit, field by field.
fn assert_state_bits_equal(label: &str, got: &ConservedState2d, want: &ConservedState2d) {
    assert_eq!(got.rho.len(), want.rho.len(), "{label}: rho length");
    assert_eq!(got.mx.len(), want.mx.len(), "{label}: mx length");
    assert_eq!(got.my.len(), want.my.len(), "{label}: my length");
    assert_eq!(got.e.len(), want.e.len(), "{label}: e length");
    for k in 0..want.rho.len() {
        assert_eq!(
            got.rho[k].to_bits(),
            want.rho[k].to_bits(),
            "{label}: rho @ {k}"
        );
        assert_eq!(
            got.mx[k].to_bits(),
            want.mx[k].to_bits(),
            "{label}: mx @ {k}"
        );
        assert_eq!(
            got.my[k].to_bits(),
            want.my[k].to_bits(),
            "{label}: my @ {k}"
        );
        assert_eq!(got.e[k].to_bits(), want.e[k].to_bits(), "{label}: e @ {k}");
    }
}

/// the eqair seed: a cold, dense capsule-regime flow with a perturbation
/// so the flux stencils see real gradients.
fn eqair_seed(g: &nufor_core::Grid2d) -> ConservedState2d {
    let n = g.nx * g.ny;
    let (rho0, u0, p0) = (0.004f64, 6960.0f64, 287.0f64);
    // equilibrium air stores the total energy; the closure converts the
    // pressure to it, so seed through the closure's own inverse.
    let e_int = nufor_core::eqair_energy(&vec![rho0; n], &vec![p0; n])
        .unwrap()
        .into_iter()
        .map(|v| v + 0.5 * u0 * u0)
        .collect::<Vec<f64>>();
    let (mx, my, e) = prim_to_cons2d(&vec![rho0; n], &vec![u0; n], &vec![0.0; n], &e_int).unwrap();
    let mut st = ConservedState2d {
        rho: vec![rho0; n],
        mx,
        my,
        e,
    };
    // a wall-adjacent perturbation: without it the gradients, the shear,
    // and the conduction are all identically zero.
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if j == 0 && i % 7 == 0 {
                st.rho[k] *= 1.05;
                st.mx[k] *= 1.10;
                st.e[k] *= 1.02;
            }
        }
    }
    st
}

/// the model-aware euler march must be bit-identical at every thread count.
#[test]
fn model_euler_march_is_bit_identical_at_every_thread_count() {
    let g = grid2d(64, 64, 0.0, 1.0, 0.0, 1.0).unwrap();
    let bc = Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::Transmissive,
        south: Bc2d::Transmissive,
        north: Bc2d::Transmissive,
    };
    let steps = 8;
    let run = |nthreads: usize| {
        let mut st = eqair_seed(&g);
        let mut last_dt = 0.0;
        for _ in 0..steps {
            let (dt, _) = advance2d_model_rk2(
                &mut st,
                &g,
                ThermoModel::EqAir { r_gas: 287.0 },
                0.4,
                true,
                &bc,
                nthreads,
                None,
            )
            .unwrap();
            last_dt = dt;
        }
        (st, last_dt)
    };
    let (reference, dt_ref) = run(1);
    for &nt in &THREAD_COUNTS {
        let (got, dt) = run(nt);
        assert_eq!(dt.to_bits(), dt_ref.to_bits(), "euler dt @ {nt} threads");
        assert_state_bits_equal(&format!("euler {nt} threads"), &got, &reference);
    }
}

/// the laminar viscous march must be bit-identical at every thread count.
/// this is the gate that covers the sharded y-face viscous flux loop.
#[test]
fn model_viscous_march_is_bit_identical_at_every_thread_count() {
    let g = grid2d(64, 64, 0.0, 1.0, 0.0, 1.0).unwrap();
    let bc = Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::Transmissive,
        south: Bc2d::Transmissive,
        north: Bc2d::Transmissive,
    };
    let (mu0, t0_ref, s_par, pr, tw) = (1.716e-5, 273.15, 110.4, 0.71, 0.0);
    let steps = 6;
    let run = |nthreads: usize| {
        let mut st = eqair_seed(&g);
        let mut last_dt = 0.0;
        for _ in 0..steps {
            let (dt, _) = advance2d_model_visc_rk2(
                &mut st,
                &g,
                ThermoModel::EqAir { r_gas: 287.0 },
                0.4,
                true,
                &bc,
                mu0,
                t0_ref,
                s_par,
                pr,
                tw,
                nthreads,
                None,
            )
            .unwrap();
            last_dt = dt;
        }
        (st, last_dt)
    };
    let (reference, dt_ref) = run(1);
    for &nt in &THREAD_COUNTS {
        let (got, dt) = run(nt);
        assert_eq!(dt.to_bits(), dt_ref.to_bits(), "viscous dt @ {nt} threads");
        assert_state_bits_equal(&format!("viscous {nt} threads"), &got, &reference);
    }
}

/// the sa coupled march must be bit-identical at every thread count.
/// this is the gate that covers the sharded sa transport.
#[test]
fn model_sa_march_is_bit_identical_at_every_thread_count() {
    let g = grid2d(64, 48, 0.0, 1.2, 0.0, 0.35).unwrap();
    let bc = Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::SupersonicOutflow,
        south: Bc2d::NoSlipWall,
        north: Bc2d::SupersonicOutflow,
    };
    let n = g.nx * g.ny;
    let mu = 4.8e-7;
    let nu_tilde_inf = 3.0 * mu;
    let (rho0, u0, p0) = (0.004f64, 6960.0f64, 287.0f64);
    let e_int = nufor_core::eqair_energy(&vec![rho0; n], &vec![p0; n])
        .unwrap()
        .into_iter()
        .map(|v| v + 0.5 * u0 * u0)
        .collect::<Vec<f64>>();
    let (mx, my, e) = prim_to_cons2d(&vec![rho0; n], &vec![u0; n], &vec![0.0; n], &e_int).unwrap();
    let seed = ConservedState2d {
        rho: vec![rho0; n],
        mx,
        my,
        e,
    };
    let steps = 6;
    let run = |nthreads: usize| {
        let mut st = seed.clone();
        let mut turb = TurbState {
            nu_tilde: vec![nu_tilde_inf; n],
            d: wall_distance2d(&g, &bc, 0.35),
            params: SaParams {
                mu,
                pr: 0.72,
                pr_t: 0.9,
                nu_tilde_inf,
            },
        };
        let mut last_dt = 0.0;
        for _ in 0..steps {
            last_dt = advance2d_sa_model_rk2(
                &mut st,
                &mut turb,
                &g,
                ThermoModel::EqAir { r_gas: 287.0 },
                0.3,
                true,
                &bc,
                mu,
                273.15,
                110.4,
                0.0,
                nthreads,
                None,
            )
            .unwrap();
        }
        (st, turb, last_dt)
    };
    let (reference, reference_turb, dt_ref) = run(1);
    for &nt in &THREAD_COUNTS {
        let (got, got_turb, dt) = run(nt);
        assert_eq!(dt.to_bits(), dt_ref.to_bits(), "sa dt @ {nt} threads");
        assert_state_bits_equal(&format!("sa {nt} threads"), &got, &reference);
        assert_eq!(
            got_turb.nu_tilde.len(),
            reference_turb.nu_tilde.len(),
            "sa nu_tilde length @ {nt} threads"
        );
        for k in 0..reference_turb.nu_tilde.len() {
            assert_eq!(
                got_turb.nu_tilde[k].to_bits(),
                reference_turb.nu_tilde[k].to_bits(),
                "sa nu_tilde @ {k} at {nt} threads"
            );
        }
    }
}

/// the body-masked march must be bit-identical at every thread count.
/// this is the gate that covers the sharded wall-flux enforcement pass.
#[test]
fn body_masked_march_is_bit_identical_at_every_thread_count() {
    let g = grid2d(64, 64, 0.0, 1.0, 0.0, 1.0).unwrap();
    let bc = Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::Transmissive,
        south: Bc2d::Transmissive,
        north: Bc2d::Transmissive,
    };
    let circle = |x: f64, y: f64| ((x - 0.5).powi(2) + (y - 0.5).powi(2)).sqrt() - 0.2;
    let steps = 6;
    let run = |nthreads: usize| {
        let mut st = eqair_seed(&g);
        let mut last_dt = 0.0;
        for _ in 0..steps {
            let (dt, _) = advance2d_model_rk2(
                &mut st,
                &g,
                ThermoModel::EqAir { r_gas: 287.0 },
                0.4,
                true,
                &bc,
                nthreads,
                Some(&circle),
            )
            .unwrap();
            last_dt = dt;
        }
        (st, last_dt)
    };
    let (reference, dt_ref) = run(1);
    for &nt in &THREAD_COUNTS {
        let (got, dt) = run(nt);
        assert_eq!(dt.to_bits(), dt_ref.to_bits(), "body dt @ {nt} threads");
        assert_state_bits_equal(&format!("body {nt} threads"), &got, &reference);
    }
}
