//! thread scaling for the production planar marches.
//!
//! `nufor bench-threads` times the lanes the cli itself calls, at every
//! requested thread count, and reports each one's wall time, its speedup
//! against the single-thread run, and whether the final state is still
//! bit-identical to that single-thread run. the parity column is the point:
//! a speedup that changed the answer would not be a speedup of the solver.
//!
//! usage:
//!     nufor bench-threads [--nx N] [--ny N] [--steps N] [--threads 1,2,4,8]
//!                         [--lanes euler,viscous,sa,body] [--repeats N]
//!                         [--model eqair|perfect] [--json OUT]

use nufor_core::{
    advance2d_model_rk2, advance2d_model_visc_rk2, advance2d_sa_model_rk2, grid2d, Bc2d,
    Boundaries2d, ConservedState2d, Grid2d, SaParams, ThermoModel, TurbState,
};
use nufor_core::{prim_to_cons2d, wall_distance2d};
use std::time::Instant;

/// the lanes the benchmark times.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Lane {
    Euler,
    Viscous,
    Sa,
    Body,
}

impl Lane {
    fn name(&self) -> &'static str {
        match self {
            Lane::Euler => "euler",
            Lane::Viscous => "viscous",
            Lane::Sa => "sa",
            Lane::Body => "body",
        }
    }
}

/// the measured result for one lane at one thread count.
struct Row {
    lane: &'static str,
    threads: usize,
    best_s: f64,
    speedup: f64,
    bit_identical: bool,
}

/// the eqair seed: a cold dense capsule-regime flow with a wall-adjacent
/// perturbation, so the flux stencils see real gradients instead of a
/// uniform field whose viscous fluxes would all be zero.
fn eqair_seed(g: &Grid2d) -> ConservedState2d {
    let n = g.nx * g.ny;
    let (rho0, u0, p0) = (0.004f64, 6960.0f64, 287.0f64);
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

/// the perfect-gas seed, the same perturbation pattern.
fn perfect_seed(g: &Grid2d, gamma: f64) -> ConservedState2d {
    let n = g.nx * g.ny;
    let (rho0, u0, p0) = (1.0f64, 6960.0f64, 1.0e5f64);
    let et = p0 / (rho0 * (gamma - 1.0)) + 0.5 * u0 * u0;
    let (mx, my, e) =
        prim_to_cons2d(&vec![rho0; n], &vec![u0; n], &vec![0.0; n], &vec![et; n]).unwrap();
    let mut st = ConservedState2d {
        rho: vec![rho0; n],
        mx,
        my,
        e,
    };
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

fn open_bc() -> Boundaries2d {
    Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::Transmissive,
        south: Bc2d::Transmissive,
        north: Bc2d::Transmissive,
    }
}

/// the sa lane's boundary set: a no-slip wall below, open elsewhere.
fn sa_bc() -> Boundaries2d {
    Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::SupersonicOutflow,
        south: Bc2d::NoSlipWall,
        north: Bc2d::SupersonicOutflow,
    }
}

/// run one lane at one thread count and return the final state.
fn run_lane(
    lane: Lane,
    g: &Grid2d,
    model: ThermoModel,
    steps: usize,
    nthreads: usize,
) -> ConservedState2d {
    let circle = |x: f64, y: f64| ((x - 0.5).powi(2) + (y - 0.5).powi(2)).sqrt() - 0.2;
    match lane {
        Lane::Euler => {
            let bc = open_bc();
            let mut st = match model {
                ThermoModel::Perfect { gamma } => perfect_seed(g, gamma),
                _ => eqair_seed(g),
            };
            for _ in 0..steps {
                advance2d_model_rk2(&mut st, g, model, 0.4, true, &bc, nthreads, None).unwrap();
            }
            st
        }
        Lane::Body => {
            let bc = open_bc();
            let mut st = match model {
                ThermoModel::Perfect { gamma } => perfect_seed(g, gamma),
                _ => eqair_seed(g),
            };
            for _ in 0..steps {
                advance2d_model_rk2(&mut st, g, model, 0.4, true, &bc, nthreads, Some(&circle))
                    .unwrap();
            }
            st
        }
        Lane::Viscous => {
            let bc = open_bc();
            let mut st = match model {
                ThermoModel::Perfect { gamma } => perfect_seed(g, gamma),
                _ => eqair_seed(g),
            };
            let (mu0, t0_ref, s_par, pr, tw) = (1.716e-5, 273.15, 110.4, 0.71, 0.0);
            for _ in 0..steps {
                advance2d_model_visc_rk2(
                    &mut st, g, model, 0.4, true, &bc, mu0, t0_ref, s_par, pr, tw, nthreads, None,
                )
                .unwrap();
            }
            st
        }
        Lane::Sa => {
            let bc = sa_bc();
            let n = g.nx * g.ny;
            let mu = 4.8e-7;
            let nu_tilde_inf = 3.0 * mu;
            let mut st = match model {
                ThermoModel::Perfect { gamma } => perfect_seed(g, gamma),
                _ => eqair_seed(g),
            };
            let mut turb = TurbState {
                nu_tilde: vec![nu_tilde_inf; n],
                d: wall_distance2d(g, &bc, 0.35),
                params: SaParams {
                    mu,
                    pr: 0.72,
                    pr_t: 0.9,
                    nu_tilde_inf,
                },
            };
            for _ in 0..steps {
                advance2d_sa_model_rk2(
                    &mut st, &mut turb, g, model, 0.3, true, &bc, mu, 273.15, 110.4, 0.0, nthreads,
                    None,
                )
                .unwrap();
            }
            st
        }
    }
}

/// compare two states field by field on their exact bits.
fn same_bits(a: &ConservedState2d, b: &ConservedState2d) -> bool {
    a.rho.len() == b.rho.len()
        && a.rho
            .iter()
            .zip(&b.rho)
            .all(|(x, y)| x.to_bits() == y.to_bits())
        && a.mx
            .iter()
            .zip(&b.mx)
            .all(|(x, y)| x.to_bits() == y.to_bits())
        && a.my
            .iter()
            .zip(&b.my)
            .all(|(x, y)| x.to_bits() == y.to_bits())
        && a.e
            .iter()
            .zip(&b.e)
            .all(|(x, y)| x.to_bits() == y.to_bits())
}

pub fn bench_threads(args: &[String]) -> i32 {
    let mut nx = 256usize;
    let mut ny = 256usize;
    let mut steps = 20usize;
    let mut repeats = 1usize;
    let mut threads: Vec<usize> = vec![1, 2, 3, 4, 5, 6, 7, 8];
    let mut lanes: Vec<Lane> = vec![Lane::Euler, Lane::Viscous, Lane::Sa, Lane::Body];
    let mut model = ThermoModel::EqAir { r_gas: 287.0 };
    let mut json_out: Option<String> = None;

    let mut i = 2;
    while i < args.len() {
        let flag = args[i].as_str();
        let value = args.get(i + 1).cloned().unwrap_or_default();
        match flag {
            "--nx" => nx = value.parse().unwrap_or(nx),
            "--ny" => ny = value.parse().unwrap_or(ny),
            "--steps" => steps = value.parse().unwrap_or(steps),
            "--repeats" => repeats = value.parse::<usize>().unwrap_or(1).max(1),
            "--threads" => {
                threads = value
                    .split(',')
                    .filter_map(|s| s.trim().parse::<usize>().ok())
                    .collect();
            }
            "--lanes" => {
                lanes = value
                    .split(',')
                    .filter_map(|s| match s.trim() {
                        "euler" => Some(Lane::Euler),
                        "viscous" => Some(Lane::Viscous),
                        "sa" => Some(Lane::Sa),
                        "body" => Some(Lane::Body),
                        _ => None,
                    })
                    .collect();
            }
            "--model" => {
                model = match value.as_str() {
                    "perfect" => ThermoModel::Perfect { gamma: 1.4 },
                    _ => ThermoModel::EqAir { r_gas: 287.0 },
                };
            }
            "--json" => json_out = Some(value),
            other => {
                eprintln!("bench-threads: unknown option {other}");
                return 2;
            }
        }
        i += 2;
    }

    let g = match grid2d(nx, ny, 0.0, 1.0, 0.0, 1.0) {
        Ok(g) => g,
        Err(e) => {
            eprintln!("mesh error: {e}");
            return 2;
        }
    };

    println!(
        "bench-threads: {}x{} mesh, {} steps, model {:?}",
        nx, ny, steps, model
    );
    println!(
        "{:<8} {:>7} {:>11} {:>8} {:>8}",
        "lane", "threads", "best_s", "speedup", "parity"
    );

    let mut rows: Vec<Row> = Vec::new();
    for lane in lanes {
        // the single-thread run is both the reference answer and the
        // speedup baseline, so its measured time is the denominator.
        let reference = run_lane(lane, &g, model, steps, 1);
        let mut base: Option<f64> = None;
        for &nt in &threads {
            let mut best = f64::INFINITY;
            let mut final_state = reference.clone();
            for _ in 0..repeats {
                let t0 = Instant::now();
                final_state = run_lane(lane, &g, model, steps, nt);
                best = best.min(t0.elapsed().as_secs_f64());
            }
            if nt == 1 {
                base = Some(best);
            }
            let parity = same_bits(&final_state, &reference);
            let speedup = match base {
                Some(b) if b > 0.0 => b / best,
                _ => f64::NAN,
            };
            rows.push(Row {
                lane: lane.name(),
                threads: nt,
                best_s: best,
                speedup,
                bit_identical: parity,
            });
            println!(
                "{:<8} {:>7} {:>11.4} {:>8.2} {:>8}",
                lane.name(),
                nt,
                best,
                speedup,
                if parity { "exact" } else { "DIFFERS" }
            );
        }
    }

    if let Some(path) = json_out {
        let mut text = String::from("{\n  \"rows\": [\n");
        for (k, r) in rows.iter().enumerate() {
            text.push_str(&format!(
                "    {{\"lane\": \"{}\", \"threads\": {}, \"best_s\": {:.6}, \"speedup\": {:.4}, \"bit_identical\": {}}}{}\n",
                r.lane,
                r.threads,
                r.best_s,
                r.speedup,
                r.bit_identical,
                if k + 1 == rows.len() { "" } else { "," }
            ));
        }
        text.push_str("  ]\n}\n");
        if let Err(e) = std::fs::write(&path, text) {
            eprintln!("json write failed: {e}");
            return 1;
        }
        println!("wrote {path}");
    }
    0
}
