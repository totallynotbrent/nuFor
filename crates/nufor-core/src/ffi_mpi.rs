//! the mpi march bridge: rust loads the case and ships flat arrays to the
//! fortran core, which does decomposition, halo exchange, and the march.
//! every call is one phase boundary; rust never calls mpi directly.

use crate::error::Error;
use crate::grid2d::Grid2d;
use crate::solver2d::Boundaries2d;
use crate::state2d::ConservedState2d;
use crate::thermo::ThermoModel;

// the fortran bridge surface (nuforbridge.f90, bind(c))
extern "C" {
    fn nfor_mpi_init(ierr: *mut i32);
    fn nfor_mpi_finalize(ierr: *mut i32);
    fn nfor_mpi_case_init(
        nx: i32,
        ny: i32,
        out_rank: *mut i32,
        out_i0: *mut i32,
        out_nx_local: *mut i32,
        ierr: *mut i32,
    );
    fn nfor_set_tgas1(
        g1: *const f64,
        g2: *const f64,
        g3: *const f64,
        g4: *const f64,
        g5: *const f64,
        g6: *const f64,
        g7: *const f64,
        g8: *const f64,
        s: *const f64,
        minus: *const i32,
        nb: i32,
        zb: *const f64,
        cg: *const f64,
        r0: f64,
        e0: f64,
    );
    fn nfor_set_cea(nr: i32, ne: i32, lr: *const f64, le: *const f64, t: *const f64, p: *const f64);
    fn nfor_mpi_step_visc(
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        nloc: i32,
        nx_l: i32,
        ny: i32,
        dx: f64,
        dy: f64,
        gamma: f64,
        cfl: f64,
        dt_cap: f64,
        bc_w: i32,
        bc_e: i32,
        bc_s: i32,
        bc_n: i32,
        bc_vals: *const f64,
        solid: *const i32,
        mu0: f64,
        t0_ref: f64,
        s_par: f64,
        pr: f64,
        tw: f64,
        r_gas: f64,
        rho2: *mut f64,
        mx2: *mut f64,
        my2: *mut f64,
        e2: *mut f64,
        dt_out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpi_step_sa(
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        nt: *const f64,
        d_slab: *const f64,
        nloc: i32,
        nx_l: i32,
        ny: i32,
        dx: f64,
        dy: f64,
        gamma: f64,
        cfl: f64,
        dt_cap: f64,
        bc_w: i32,
        bc_e: i32,
        bc_s: i32,
        bc_n: i32,
        bc_vals: *const f64,
        solid: *const i32,
        mu0: f64,
        t0_ref: f64,
        s_par: f64,
        pr: f64,
        pr_t: f64,
        tw: f64,
        r_gas: f64,
        nt_inf: f64,
        rho2: *mut f64,
        mx2: *mut f64,
        my2: *mut f64,
        e2: *mut f64,
        nt2: *mut f64,
        dt_out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpi_gather_nt(
        nt: *const f64,
        nloc: i32,
        nx: i32,
        ny: i32,
        out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpi_step(
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        nloc: i32,
        nx_l: i32,
        ny: i32,
        dx: f64,
        dy: f64,
        gamma: f64,
        cfl: f64,
        dt_cap: f64,
        bc_w: i32,
        bc_e: i32,
        bc_s: i32,
        bc_n: i32,
        bc_vals: *const f64,
        solid: *const i32,
        rho2: *mut f64,
        mx2: *mut f64,
        my2: *mut f64,
        e2: *mut f64,
        dt_out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpi_rank(rank: *mut i32);
    fn nfor_mpi_step_2t(
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        ev: *const f64,
        nloc: i32,
        nx_l: i32,
        ny: i32,
        dx: f64,
        dy: f64,
        gamma: f64,
        cfl: f64,
        dt_cap: f64,
        bc_w: i32,
        bc_e: i32,
        bc_s: i32,
        bc_n: i32,
        bc_vals: *const f64,
        solid: *const i32,
        rho2: *mut f64,
        mx2: *mut f64,
        my2: *mut f64,
        e2: *mut f64,
        ev2: *mut f64,
        dt_out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpi_bcast4(buf: *mut f64, n4: i32, ierr: *mut i32);
    fn nfor_mpi_step_pg2t(
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        ev: *const f64,
        nloc: i32,
        nx_l: i32,
        ny: i32,
        dx: f64,
        dy: f64,
        gamma: f64,
        cfl: f64,
        dt_cap: f64,
        bc_w: i32,
        bc_e: i32,
        bc_s: i32,
        bc_n: i32,
        bc_vals: *const f64,
        solid: *const i32,
        rho2: *mut f64,
        mx2: *mut f64,
        my2: *mut f64,
        e2: *mut f64,
        ev2: *mut f64,
        dt_out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpi_step_pg(
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        nloc: i32,
        nx_l: i32,
        ny: i32,
        dx: f64,
        dy: f64,
        gamma: f64,
        cfl: f64,
        dt_cap: f64,
        bc_w: i32,
        bc_e: i32,
        bc_s: i32,
        bc_n: i32,
        bc_vals: *const f64,
        solid: *const i32,
        rho2: *mut f64,
        mx2: *mut f64,
        my2: *mut f64,
        e2: *mut f64,
        dt_out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpi_step_pg_visc(
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        nloc: i32,
        nx_l: i32,
        ny: i32,
        dx: f64,
        dy: f64,
        gamma: f64,
        cfl: f64,
        dt_cap: f64,
        bc_w: i32,
        bc_e: i32,
        bc_s: i32,
        bc_n: i32,
        bc_vals: *const f64,
        solid: *const i32,
        mu0: f64,
        t0_ref: f64,
        s_param: f64,
        pr: f64,
        wall_temperature: f64,
        rho2: *mut f64,
        mx2: *mut f64,
        my2: *mut f64,
        e2: *mut f64,
        dt_out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpi_step_pg_sa(
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        nt: *const f64,
        d_slab: *const f64,
        nloc: i32,
        nx_l: i32,
        ny: i32,
        dx: f64,
        dy: f64,
        gamma: f64,
        cfl: f64,
        dt_cap: f64,
        bc_w: i32,
        bc_e: i32,
        bc_s: i32,
        bc_n: i32,
        bc_vals: *const f64,
        solid: *const i32,
        mu0: f64,
        t0_ref: f64,
        s_param: f64,
        pr: f64,
        pr_t: f64,
        wall_temperature: f64,
        nt_inf: f64,
        rho2: *mut f64,
        mx2: *mut f64,
        my2: *mut f64,
        e2: *mut f64,
        nt2: *mut f64,
        dt_out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpi_gather(
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        nloc: i32,
        nx: i32,
        ny: i32,
        out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpi_gather_nf(
        fields: *const f64,
        nf: i32,
        nloc: i32,
        nx: i32,
        ny: i32,
        out: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpipark5_march(
        nx: i32,
        ny: i32,
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e_tot: *const f64,
        ys: *const f64,
        dxs: *const f64,
        dys: *const f64,
        faces_y: *const f64,
        geom: i32,
        visc: i32,
        cfl: f64,
        bc_w: i32,
        bc_e: i32,
        bc_s: i32,
        bc_n: i32,
        bc_vals: *const f64,
        y_fill: *const f64,
        solid: *const i32,
        tw: f64,
        x0off: f64,
        rho_o: *mut f64,
        mx_o: *mut f64,
        my_o: *mut f64,
        e_o: *mut f64,
        ys_o: *mut f64,
        dt_out: *mut f64,
        err: *mut i32,
    );
    fn nfor_mpipark5_init(
        nx: i32,
        ny: i32,
        out_rank: *mut i32,
        out_i0: *mut i32,
        out_nx_local: *mut i32,
        ierr: *mut i32,
    );

    fn nfor_mpicomb_march(
        nx: i32,
        ny: i32,
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e_tot: *const f64,
        ys: *const f64,
        dxs: *const f64,
        dys: *const f64,
        faces_y: *const f64,
        cfl: f64,
        react: i32,
        bc_w: i32,
        bc_e: i32,
        bc_s: i32,
        bc_n: i32,
        bc_vals: *const f64,
        y_fill: *const f64,
        rho_o: *mut f64,
        mx_o: *mut f64,
        my_o: *mut f64,
        e_o: *mut f64,
        ys_o: *mut f64,
        dt_out: *mut f64,
        err: *mut i32,
    );
    fn nfor_mpipark5_carrier(
        nx_local: i32,
        ny_local: i32,
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        y: *const f64,
        bc_w: i32,
        bc_e: i32,
        bc_vals: *const f64,
        y_fill: *const f64,
        rho_g: *mut f64,
        u_g: *mut f64,
        v_g: *mut f64,
        ei_g: *mut f64,
        yg: *mut f64,
        max_diff: *mut f64,
        ierr: *mut i32,
    );
    fn nfor_mpipark5_rank(out_rank: *mut i32, ierr: *mut i32);
    fn nfor_mpipark5_gather(nx: i32, ny: i32, y: *const f64, out_y: *mut f64, ierr: *mut i32);
}

/// one mpi session per process: init once on first use, finalized at exit
/// through the process-lifetime leak (mpi forbids re-init after finalize, so
/// the session deliberately never drops).
pub struct MpiSession;

static INITED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

impl MpiSession {
    /// initialize mpi exactly once per process (idempotent).
    pub fn new() -> Result<Self, Error> {
        static ONCE: std::sync::Once = std::sync::Once::new();
        ONCE.call_once(|| {
            let mut ierr: i32 = 0;
            unsafe { nfor_mpi_init(&mut ierr) };
            INITED.store(ierr == 0, std::sync::atomic::Ordering::Release);
        });
        if !INITED.load(std::sync::atomic::Ordering::Acquire) {
            return Err(Error::InvalidArgs);
        }
        Ok(Self)
    }

    /// build this rank's decomposition; returns (rank, global x offset,
    /// local slab width).
    pub fn case_init(nx: usize, ny: usize) -> Result<(i32, i32, i32), Error> {
        let mut rank: i32 = 0;
        let mut i0: i32 = 0;
        let mut nx_local: i32 = 0;
        let mut ierr: i32 = 0;
        unsafe {
            nfor_mpi_case_init(
                nx as i32,
                ny as i32,
                &mut rank,
                &mut i0,
                &mut nx_local,
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        Ok((rank, i0, nx_local))
    }
}

/// gather `nf` plane-major local slabs (`fields[f*nloc + k]`, one plane per
/// field) to rank 0's full-domain buffer `out[f*nx*ny + k]`, using the same
/// x-slab decomposition as the conserved gather. every rank calls it; only
/// rank 0's `out` is written. this is the species-plane companion of
/// [`nfor_mpi_gather`] (phase f3): composition rides the march unsigned.
pub fn gather_fields_mpi(
    fields: &[f64],
    nf: usize,
    nloc: usize,
    nx: usize,
    ny: usize,
) -> Result<Vec<f64>, Error> {
    MpiSession::new()?;
    let mut out = vec![0.0f64; nf * nx * ny];
    let mut ierr: i32 = 0;
    unsafe {
        nfor_mpi_gather_nf(
            fields.as_ptr(),
            nf as i32,
            nloc as i32,
            nx as i32,
            ny as i32,
            out.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    Ok(out)
}

/// ship the tgas1 face-fit tables (once per process, before marching).
pub fn ship_tgas1_tables() {
    use crate::eqair::tgas1_tables;
    let tb = tgas1_tables();
    // the fortran dummies are explicit-shape (NB, k) arrays: fortran
    // stores them column-major, so ship each column (per-component
    // across blocks) contiguously instead of the rust's per-block rows.
    let flat2 = |a: &[(f64, f64)]| -> Vec<f64> {
        let mut out = Vec::with_capacity(a.len() * 2);
        for c in 0..2 {
            for b in a {
                out.push([b.0, b.1][c]);
            }
        }
        out
    };
    let flat3 = |a: &[(f64, f64, f64)]| -> Vec<f64> {
        let mut out = Vec::with_capacity(a.len() * 3);
        for c in 0..3 {
            for b in a {
                out.push([b.0, b.1, b.2][c]);
            }
        }
        out
    };
    let flat2pad = |a: &[(f64, f64)]| -> Vec<f64> {
        let mut out = Vec::with_capacity(a.len() * 3);
        for c in 0..3 {
            for b in a {
                out.push([b.0, b.1, 0.0][c]);
            }
        }
        out
    };
    let flat4 = |a: &[(f64, f64, f64, f64)]| -> Vec<f64> {
        let mut out = Vec::with_capacity(a.len() * 4);
        for c in 0..4 {
            for b in a {
                out.push([b.0, b.1, b.2, b.3][c]);
            }
        }
        out
    };
    let g1 = flat2(&tb.g1);
    let g5 = flat2(&tb.g5);
    let g2 = flat2pad(&tb.g2);
    let g3 = flat3(&tb.g3);
    let g4 = flat3(&tb.g4);
    let g6 = flat2pad(&tb.g6);
    let g7 = flat3(&tb.g7);
    let g8 = flat3(&tb.g8);
    let s = flat4(&tb.s);
    let minus: Vec<i32> = tb.minus.iter().map(|&m| m as i32).collect();
    // zb lands in a fortran (3,5) dummy: column-major, so ship the
    // transpose (per-column across regions).
    let zb: Vec<f64> = (0..5)
        .flat_map(|c| (0..3).map(move |r| tb.z_breaks[r][c]))
        .collect();
    unsafe {
        nfor_set_tgas1(
            g1.as_ptr(),
            g2.as_ptr(),
            g3.as_ptr(),
            g4.as_ptr(),
            g5.as_ptr(),
            g6.as_ptr(),
            g7.as_ptr(),
            g8.as_ptr(),
            s.as_ptr(),
            minus.as_ptr(),
            12,
            zb.as_ptr(),
            tb.cold_gamm.as_ptr(),
            tb.rho0,
            tb.e0,
        );
    }
}

/// ship the cea table to the fortran side (once per process, before marching).
pub fn ship_cea_table() {
    // the rust table lives in eqair_cea as a private OnceLock; re-derive the
    // flat axes+values from the same include! source by calling its public
    // surface: p_t_at over every node would be roundabout. instead parse the
    // same tsv here (identical file, identical numbers).
    let raw = include_str!("../data/cea_eqair_table.tsv");
    let lines: Vec<&str> = raw.lines().collect();
    let first = lines[0].split_whitespace().collect::<Vec<_>>();
    let nr: usize = first[0].parse().unwrap_or(40);
    let ne: usize = first[1].parse().unwrap_or(60);
    let mut lr = Vec::with_capacity(nr);
    let mut le = Vec::with_capacity(ne);
    for s in lines[1].split_whitespace() {
        lr.push(s.parse::<f64>().unwrap_or(0.0));
    }
    for s in lines[2].split_whitespace() {
        le.push(s.parse::<f64>().unwrap_or(0.0));
    }
    let mut t = Vec::with_capacity(nr * ne);
    let mut p = Vec::with_capacity(nr * ne);
    // replicate the eqair_cea parser exactly: data begins on line index 3
    // (0-based). parity with the rust table requires the same start.
    for ln in lines.iter().skip(3).take(nr * ne) {
        let mut it = ln.split_whitespace();
        t.push(it.next().and_then(|s| s.parse().ok()).unwrap_or(300.0));
        p.push(it.next().and_then(|s| s.parse().ok()).unwrap_or(101325.0));
    }
    while t.len() < nr * ne {
        t.push(300.0);
        p.push(101325.0);
    }
    unsafe {
        nfor_set_cea(
            nr as i32,
            ne as i32,
            lr.as_ptr(),
            le.as_ptr(),
            t.as_ptr(),
            p.as_ptr(),
        );
    }
}

/// the mpi march driver for one euler_2d case: runs the full march on the
/// fortran side, gathering snapshots to rank 0 at the requested intervals.
/// only rank 0 returns output; other ranks return an empty log.
pub struct MpiMarchResult {
    /// rank 0 only: the final gathered state (full domain, row-major).
    pub state: Option<ConservedState2d>,
    /// rank 0 only: the run-log line fields.
    pub steps: usize,
    pub time: f64,
    pub wall: f64,
    pub dt_last: f64,
}

// the step surface mirrors advance2d_model plus the mpi gather contract.
#[allow(clippy::too_many_arguments)]
pub fn march_euler2d_mpi(
    state0: &ConservedState2d,
    g: &Grid2d,
    model: ThermoModel,
    bc: &Boundaries2d,
    cfl: f64,
    final_time: f64,
    max_steps: usize,
    solid: &[bool],
) -> Result<MpiMarchResult, Error> {
    if !matches!(model, ThermoModel::EqAir { .. }) {
        // v1 gates the mpi march to the eqair capsule path; other closures
        // stay on the rust march until phase F2.
        return Err(Error::InvalidArgs);
    }
    // the process-global mpi session: init once, never finalize (the march
    // may be invoked repeatedly and mpi_init after finalize aborts).
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny).map_err(|e| {
        eprintln!("dbg: case_init failed nx={} ny={}", g.nx, g.ny);
        e
    })?;
    let nx_local = nx_local_i as usize;
    // ship the closure tables once per process: the march may be invoked
    // repeatedly (cli chunked mode) and re-shipping reallocates the fortran
    // cea allocatables every call.
    static SHIPPED: std::sync::Once = std::sync::Once::new();
    SHIPPED.call_once(|| {
        ship_cea_table();
        ship_tgas1_tables();
    });

    let n = g.nx * g.ny;
    // carve this rank's slab from the full-domain state (row-major j*nx+i)
    let mut rho_l = vec![0.0f64; nx_local * g.ny];
    let mut mx_l = vec![0.0f64; nx_local * g.ny];
    let mut my_l = vec![0.0f64; nx_local * g.ny];
    let mut e_l = vec![0.0f64; nx_local * g.ny];
    for j in 0..g.ny {
        for i in 0..nx_local {
            let k_src = j * g.nx + i0 as usize + i;
            let k_dst = j * nx_local + i;
            rho_l[k_dst] = state0.rho[k_src];
            mx_l[k_dst] = state0.mx[k_src];
            my_l[k_dst] = state0.my[k_src];
            e_l[k_dst] = state0.e[k_src];
        }
    }
    let solid_i32: Vec<i32> = {
        let mut s = vec![0i32; nx_local * g.ny];
        for j in 0..g.ny {
            for i in 0..nx_local {
                s[j * nx_local + i] = solid[j * g.nx + i0 as usize + i] as i32;
            }
        }
        s
    };

    // bc codes for fortran: 0=transmissive 1=inflow 2=outflow 3=slip 4=noslip.
    // each side ships [rho, u, v, p, ein_inflow]; ein is the closure-inverted
    // internal energy of the inflow state (ghost seeding for var 5) and is
    // only read when the side's code is inflow.
    let bc_code = |b: &crate::solver2d::Bc2d| -> (i32, [f64; 5]) {
        use crate::solver2d::Bc2d::*;
        match b {
            Transmissive | SupersonicOutflow => (0, [0.0; 5]),
            SupersonicInflow { rho, u, v, p, .. } => {
                let ein = crate::eqair::energy_from_pressure(&[*rho], &[*p])
                    .ok()
                    .and_then(|v| v.first().copied())
                    .unwrap_or(0.0);
                (1, [*rho, *u, *v, *p, ein])
            }
            SlipWall => (3, [0.0; 5]),
            NoSlipWall => (4, [0.0; 5]),
            ProfileInflow { .. } => (1, [0.0; 5]),
            // the reservoir inflow expands to the edge cell's own closure
            // value, so the ghost follows the march. the payload carries
            // the reservoir's stagnation state.
            ReservoirInflow {
                pt,
                tt,
                gamma,
                gas_const,
            } => (5, [*pt, *tt, *gamma, *gas_const, 0.0]),
            // the real-gas reservoir and the subsonic back-pressure outflow
            // are rust-lane bcs (the nozzle case marches the axi lane in
            // rust); a fortran-marched case that carries them falls back
            // to the transmissive ghost until the mpi lane learns them.
            ReservoirInflowRealGas { .. } | SubsonicOutflow { .. } => (0, [0.0; 5]),
        }
    };
    let (bw, bvw) = bc_code(&bc.west);
    let (be, bve) = bc_code(&bc.east);
    let (bs, bvs) = bc_code(&bc.south);
    let (bn, bvn) = bc_code(&bc.north);
    let _ = (bvw, bve, bvs, bvn); // v1: capsule bcs are w/s inflow, e/n outflow
    let bc_vals = [bvw, bve, bvs, bvn].concat();

    let dt_cap = final_time;
    let mut t: f64 = 0.0;
    let mut steps: usize = 0;
    let mut dt_last: f64 = 0.0;
    let wall_start = std::time::Instant::now();
    let mut ierr: i32 = 0;
    let mut rho2 = vec![0.0f64; rho_l.len()];
    let mut mx2 = vec![0.0f64; mx_l.len()];
    let mut my2 = vec![0.0f64; my_l.len()];
    let mut e2 = vec![0.0f64; e_l.len()];

    while t < final_time && steps < max_steps {
        let mut dt: f64 = 0.0;
        unsafe {
            nfor_mpi_step(
                rho_l.as_ptr(),
                mx_l.as_ptr(),
                my_l.as_ptr(),
                e_l.as_ptr(),
                rho_l.len() as i32,
                nx_local as i32,
                g.ny as i32,
                g.dx,
                g.dy,
                1.4,
                cfl,
                dt_cap,
                bw,
                be,
                bs,
                bn,
                bc_vals.as_ptr(),
                solid_i32.as_ptr(),
                rho2.as_mut_ptr(),
                mx2.as_mut_ptr(),
                my2.as_mut_ptr(),
                e2.as_mut_ptr(),
                &mut dt,
                &mut ierr,
            );
        }
        if ierr != 0 {
            eprintln!("dbg: nfor_mpi_step ierr={ierr} at step {steps}");
            return Err(Error::InvalidArgs);
        }
        std::mem::swap(&mut rho_l, &mut rho2);
        std::mem::swap(&mut mx_l, &mut mx2);
        std::mem::swap(&mut my_l, &mut my2);
        std::mem::swap(&mut e_l, &mut e2);
        t += dt;
        dt_last = dt;
        steps += 1;
    }
    let wall = wall_start.elapsed().as_secs_f64();

    // gather to rank 0 and rebuild the full-domain state there
    let mut gathered = vec![0.0f64; 4 * n];
    unsafe {
        nfor_mpi_gather(
            rho_l.as_ptr(),
            mx_l.as_ptr(),
            my_l.as_ptr(),
            e_l.as_ptr(),
            rho_l.len() as i32,
            g.nx as i32,
            g.ny as i32,
            gathered.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    let state = if rank == 0 {
        let mut st = ConservedState2d {
            rho: vec![0.0; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for k in 0..n {
            st.rho[k] = gathered[k * 4];
            st.mx[k] = gathered[k * 4 + 1];
            st.my[k] = gathered[k * 4 + 2];
            st.e[k] = gathered[k * 4 + 3];
        }
        Some(st)
    } else {
        None
    };
    Ok(MpiMarchResult {
        state,
        steps,
        time: t,
        wall,
        dt_last,
    })
}

/// the viscous mpi march driver: the same slab carve, bc mapping, and
/// gather contract as the euler march, but the fortran side runs the
/// two-stage heun euler + viscous step per call (sutherland mu from the
/// cea closure temperature, one-sided no-slip wall shear, isothermal or
/// adiabatic wall). only rank 0 returns output.
#[allow(clippy::too_many_arguments)]
pub fn march_viscous2d_mpi(
    state0: &ConservedState2d,
    g: &Grid2d,
    model: ThermoModel,
    bc: &Boundaries2d,
    cfl: f64,
    final_time: f64,
    max_steps: usize,
    solid: &[bool],
    mu0: f64,
    pr: f64,
    wall_temperature: f64,
) -> Result<MpiMarchResult, Error> {
    if !matches!(model, ThermoModel::EqAir { .. }) {
        return Err(Error::InvalidArgs);
    }
    let model_r_gas = match model {
        ThermoModel::EqAir { r_gas } => r_gas,
        _ => 287.0,
    };
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let nx_local = nx_local_i as usize;
    static SHIPPED_V: std::sync::Once = std::sync::Once::new();
    SHIPPED_V.call_once(|| {
        ship_cea_table();
        ship_tgas1_tables();
    });

    let n = g.nx * g.ny;
    let mut rho_l = vec![0.0f64; nx_local * g.ny];
    let mut mx_l = vec![0.0f64; nx_local * g.ny];
    let mut my_l = vec![0.0f64; nx_local * g.ny];
    let mut e_l = vec![0.0f64; nx_local * g.ny];
    for j in 0..g.ny {
        for i in 0..nx_local {
            let k_src = j * g.nx + i0 as usize + i;
            let k_dst = j * nx_local + i;
            rho_l[k_dst] = state0.rho[k_src];
            mx_l[k_dst] = state0.mx[k_src];
            my_l[k_dst] = state0.my[k_src];
            e_l[k_dst] = state0.e[k_src];
        }
    }
    let solid_i32: Vec<i32> = {
        let mut s = vec![0i32; nx_local * g.ny];
        for j in 0..g.ny {
            for i in 0..nx_local {
                s[j * nx_local + i] = solid[j * g.nx + i0 as usize + i] as i32;
            }
        }
        s
    };
    let bc_code = |b: &crate::solver2d::Bc2d| -> (i32, [f64; 5]) {
        use crate::solver2d::Bc2d::*;
        match b {
            Transmissive | SupersonicOutflow => (0, [0.0; 5]),
            SupersonicInflow { rho, u, v, p, .. } => {
                let ein = crate::eqair::energy_from_pressure(&[*rho], &[*p])
                    .ok()
                    .and_then(|v| v.first().copied())
                    .unwrap_or(0.0);
                (1, [*rho, *u, *v, *p, ein])
            }
            SlipWall => (3, [0.0; 5]),
            NoSlipWall => (4, [0.0; 5]),
            ProfileInflow { .. } => (1, [0.0; 5]),
            // the reservoir inflow expands to the edge cell's own closure
            // value, so the ghost follows the march. the payload carries
            // the reservoir's stagnation state.
            ReservoirInflow {
                pt,
                tt,
                gamma,
                gas_const,
            } => (5, [*pt, *tt, *gamma, *gas_const, 0.0]),
            // the real-gas reservoir and the subsonic back-pressure outflow
            // are rust-lane bcs (the nozzle case marches the axi lane in
            // rust); a fortran-marched case that carries them falls back
            // to the transmissive ghost until the mpi lane learns them.
            ReservoirInflowRealGas { .. } | SubsonicOutflow { .. } => (0, [0.0; 5]),
        }
    };
    let (bw, bvw) = bc_code(&bc.west);
    let (be, bve) = bc_code(&bc.east);
    let (bs, bvs) = bc_code(&bc.south);
    let (bn, bvn) = bc_code(&bc.north);
    let _ = (bvw, bve, bvs, bvn);
    let bc_vals = [bvw, bve, bvs, bvn].concat();

    let dt_cap = final_time;
    let mut t: f64 = 0.0;
    let mut steps: usize = 0;
    let mut dt_last: f64 = 0.0;
    let wall_start = std::time::Instant::now();
    let mut ierr: i32 = 0;
    let mut rho2 = vec![0.0f64; rho_l.len()];
    let mut mx2 = vec![0.0f64; mx_l.len()];
    let mut my2 = vec![0.0f64; my_l.len()];
    let mut e2 = vec![0.0f64; e_l.len()];

    while t < final_time && steps < max_steps {
        let mut dt: f64 = 0.0;
        unsafe {
            nfor_mpi_step_visc(
                rho_l.as_ptr(),
                mx_l.as_ptr(),
                my_l.as_ptr(),
                e_l.as_ptr(),
                rho_l.len() as i32,
                nx_local as i32,
                g.ny as i32,
                g.dx,
                g.dy,
                1.4,
                cfl,
                dt_cap,
                bw,
                be,
                bs,
                bn,
                bc_vals.as_ptr(),
                solid_i32.as_ptr(),
                mu0,
                273.15,
                110.4,
                pr,
                wall_temperature,
                model_r_gas,
                rho2.as_mut_ptr(),
                mx2.as_mut_ptr(),
                my2.as_mut_ptr(),
                e2.as_mut_ptr(),
                &mut dt,
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        std::mem::swap(&mut rho_l, &mut rho2);
        std::mem::swap(&mut mx_l, &mut mx2);
        std::mem::swap(&mut my_l, &mut my2);
        std::mem::swap(&mut e_l, &mut e2);
        t += dt;
        dt_last = dt;
        steps += 1;
    }
    let wall = wall_start.elapsed().as_secs_f64();

    let mut gathered = vec![0.0f64; 4 * n];
    unsafe {
        nfor_mpi_gather(
            rho_l.as_ptr(),
            mx_l.as_ptr(),
            my_l.as_ptr(),
            e_l.as_ptr(),
            rho_l.len() as i32,
            g.nx as i32,
            g.ny as i32,
            gathered.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    let state = if rank == 0 {
        let mut st = ConservedState2d {
            rho: vec![0.0; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for k in 0..n {
            st.rho[k] = gathered[k * 4];
            st.mx[k] = gathered[k * 4 + 1];
            st.my[k] = gathered[k * 4 + 2];
            st.e[k] = gathered[k * 4 + 3];
        }
        Some(st)
    } else {
        None
    };
    Ok(MpiMarchResult {
        state,
        steps,
        time: t,
        wall,
        dt_last,
    })
}

/// the mpi rans march: one coupled sa heun step per call through the
/// fortran core. nu_tilde and the wall distance travel with the state;
/// the gathered nu_tilde returns alongside the state on rank 0.
/// mirrors march_viscous2d_mpi's structure: caller owns the chunking.
#[allow(clippy::too_many_arguments)]
pub fn march_rans2d_mpi(
    state0: &ConservedState2d,
    turb0: &crate::turb2d::TurbState,
    g: &Grid2d,
    model: ThermoModel,
    bc: &Boundaries2d,
    cfl: f64,
    max_steps: usize,
    solid: &[bool],
    mu0: f64,
    pr: f64,
    pr_t: f64,
    wall_temperature: f64,
) -> Result<(MpiMarchResult, Option<Vec<f64>>), Error> {
    if !matches!(model, ThermoModel::EqAir { .. }) {
        return Err(Error::InvalidArgs);
    }
    let model_r_gas = match model {
        ThermoModel::EqAir { r_gas } => r_gas,
        _ => 287.0,
    };
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let nx_local = nx_local_i as usize;
    static SHIPPED_S: std::sync::Once = std::sync::Once::new();
    SHIPPED_S.call_once(|| {
        ship_cea_table();
        ship_tgas1_tables();
    });

    let n = g.nx * g.ny;
    let mut rho_l = vec![0.0f64; nx_local * g.ny];
    let mut mx_l = vec![0.0f64; nx_local * g.ny];
    let mut my_l = vec![0.0f64; nx_local * g.ny];
    let mut e_l = vec![0.0f64; nx_local * g.ny];
    let mut nt_l = vec![0.0f64; nx_local * g.ny];
    let mut d_l = vec![0.0f64; nx_local * g.ny];
    for j in 0..g.ny {
        for i in 0..nx_local {
            let k_src = j * g.nx + i0 as usize + i;
            let k_dst = j * nx_local + i;
            rho_l[k_dst] = state0.rho[k_src];
            mx_l[k_dst] = state0.mx[k_src];
            my_l[k_dst] = state0.my[k_src];
            e_l[k_dst] = state0.e[k_src];
            nt_l[k_dst] = turb0.nu_tilde[k_src];
            d_l[k_dst] = turb0.d[k_src];
        }
    }
    let solid_i32: Vec<i32> = {
        let mut s = vec![0i32; nx_local * g.ny];
        for j in 0..g.ny {
            for i in 0..nx_local {
                s[j * nx_local + i] = solid[j * g.nx + i0 as usize + i] as i32;
            }
        }
        s
    };
    let bc_code = |b: &crate::solver2d::Bc2d| -> (i32, [f64; 5]) {
        use crate::solver2d::Bc2d::*;
        match b {
            Transmissive | SupersonicOutflow => (0, [0.0; 5]),
            SupersonicInflow { rho, u, v, p, .. } => {
                let ein = crate::eqair::energy_from_pressure(&[*rho], &[*p])
                    .ok()
                    .and_then(|v| v.first().copied())
                    .unwrap_or(0.0);
                (1, [*rho, *u, *v, *p, ein])
            }
            SlipWall => (3, [0.0; 5]),
            NoSlipWall => (4, [0.0; 5]),
            ProfileInflow { .. } => (1, [0.0; 5]),
            // the reservoir inflow expands to the edge cell's own closure
            // value, so the ghost follows the march. the payload carries
            // the reservoir's stagnation state.
            ReservoirInflow {
                pt,
                tt,
                gamma,
                gas_const,
            } => (5, [*pt, *tt, *gamma, *gas_const, 0.0]),
            // the real-gas reservoir and the subsonic back-pressure outflow
            // are rust-lane bcs (the nozzle case marches the axi lane in
            // rust); a fortran-marched case that carries them falls back
            // to the transmissive ghost until the mpi lane learns them.
            ReservoirInflowRealGas { .. } | SubsonicOutflow { .. } => (0, [0.0; 5]),
        }
    };
    let (bw, bvw) = bc_code(&bc.west);
    let (be, bve) = bc_code(&bc.east);
    let (bs, bvs) = bc_code(&bc.south);
    let (bn, bvn) = bc_code(&bc.north);
    let _ = (bvw, bve, bvs, bvn);
    let bc_vals = [bvw, bve, bvs, bvn].concat();

    let sa = turb0.params;
    let mut t: f64 = 0.0;
    let mut steps: usize = 0;
    let mut dt_last: f64 = 0.0;
    let wall_start = std::time::Instant::now();
    let mut ierr: i32 = 0;
    let mut rho2 = vec![0.0f64; rho_l.len()];
    let mut mx2 = vec![0.0f64; mx_l.len()];
    let mut my2 = vec![0.0f64; my_l.len()];
    let mut e2 = vec![0.0f64; e_l.len()];
    let mut nt2 = vec![0.0f64; nt_l.len()];

    while steps < max_steps {
        // the sa diffusivity cap is global, and the fortran step reduces
        // it over the ranks itself. passing a local cap here would only
        // be safe while the local value stays looser than the global
        // one, so the cap is left non-binding here and the fortran side
        // owns it.
        let mut dt: f64 = 0.0;
        unsafe {
            nfor_mpi_step_sa(
                rho_l.as_ptr(),
                mx_l.as_ptr(),
                my_l.as_ptr(),
                e_l.as_ptr(),
                nt_l.as_ptr(),
                d_l.as_ptr(),
                rho_l.len() as i32,
                nx_local as i32,
                g.ny as i32,
                g.dx,
                g.dy,
                1.4,
                cfl,
                f64::INFINITY,
                bw,
                be,
                bs,
                bn,
                bc_vals.as_ptr(),
                solid_i32.as_ptr(),
                mu0,
                273.15,
                110.4,
                pr,
                pr_t,
                wall_temperature,
                model_r_gas,
                sa.nu_tilde_inf,
                rho2.as_mut_ptr(),
                mx2.as_mut_ptr(),
                my2.as_mut_ptr(),
                e2.as_mut_ptr(),
                nt2.as_mut_ptr(),
                &mut dt,
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        std::mem::swap(&mut rho_l, &mut rho2);
        std::mem::swap(&mut mx_l, &mut mx2);
        std::mem::swap(&mut my_l, &mut my2);
        std::mem::swap(&mut e_l, &mut e2);
        std::mem::swap(&mut nt_l, &mut nt2);
        t += dt;
        dt_last = dt;
        steps += 1;
    }
    let wall = wall_start.elapsed().as_secs_f64();

    // gather state + nu_tilde
    let mut gathered = vec![0.0f64; 4 * n];
    let mut gathered_nt = vec![0.0f64; n];
    unsafe {
        nfor_mpi_gather(
            rho_l.as_ptr(),
            mx_l.as_ptr(),
            my_l.as_ptr(),
            e_l.as_ptr(),
            rho_l.len() as i32,
            g.nx as i32,
            g.ny as i32,
            gathered.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    unsafe {
        nfor_mpi_gather_nt(
            nt_l.as_ptr(),
            nt_l.len() as i32,
            g.nx as i32,
            g.ny as i32,
            gathered_nt.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    // rank 0 assembled the global plane; every rank marches on the same
    // turbulence field, so the plane travels to all of them. without this
    // the non-root ranks re-carve the next chunk from the seed value.
    mpi_bcast_field(&mut gathered_nt)?;
    let nt_out = Some(gathered_nt);
    let state = if rank == 0 {
        let mut st = ConservedState2d {
            rho: vec![0.0; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for k in 0..n {
            st.rho[k] = gathered[k * 4];
            st.mx[k] = gathered[k * 4 + 1];
            st.my[k] = gathered[k * 4 + 2];
            st.e[k] = gathered[k * 4 + 3];
        }
        Some(st)
    } else {
        None
    };
    Ok((
        MpiMarchResult {
            state,
            steps,
            time: t,
            wall,
            dt_last,
        },
        nt_out,
    ))
}

/// the mpi two-temperature march: the euler heun step through the fortran
/// core, then the 2t substep advancing the e_v plane on the post-march
/// state (operator split, mirroring the serial park2t_substep lane). the
/// plane's halo crosses the rank seam inside nfor_mpi_step_2t; the
/// gathered plane is broadcast back to every rank so the next chunk's
/// slab carves from the same numbers, the way the rans lane carries
/// nu_tilde.
#[allow(clippy::too_many_arguments)]
pub fn march_2t2d_mpi(
    state0: &ConservedState2d,
    ev0: &[f64],
    g: &Grid2d,
    model: ThermoModel,
    bc: &Boundaries2d,
    cfl: f64,
    final_time: f64,
    max_steps: usize,
    solid: &[bool],
) -> Result<(MpiMarchResult, Option<Vec<f64>>), Error> {
    if !matches!(model, ThermoModel::EqAir { .. }) {
        return Err(Error::InvalidArgs);
    }
    let n = g.nx * g.ny;
    if ev0.len() != n || solid.len() != n {
        return Err(Error::InvalidArgs);
    }
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let nx_local = nx_local_i as usize;
    static SHIPPED_T: std::sync::Once = std::sync::Once::new();
    SHIPPED_T.call_once(|| {
        ship_cea_table();
        ship_tgas1_tables();
    });

    let mut rho_l = vec![0.0f64; nx_local * g.ny];
    let mut mx_l = vec![0.0f64; nx_local * g.ny];
    let mut my_l = vec![0.0f64; nx_local * g.ny];
    let mut e_l = vec![0.0f64; nx_local * g.ny];
    let mut ev_l = vec![0.0f64; nx_local * g.ny];
    for j in 0..g.ny {
        for i in 0..nx_local {
            let k_src = j * g.nx + i0 as usize + i;
            let k_dst = j * nx_local + i;
            rho_l[k_dst] = state0.rho[k_src];
            mx_l[k_dst] = state0.mx[k_src];
            my_l[k_dst] = state0.my[k_src];
            e_l[k_dst] = state0.e[k_src];
            ev_l[k_dst] = ev0[k_src];
        }
    }
    let solid_i32: Vec<i32> = {
        let mut s = vec![0i32; nx_local * g.ny];
        for j in 0..g.ny {
            for i in 0..nx_local {
                s[j * nx_local + i] = solid[j * g.nx + i0 as usize + i] as i32;
            }
        }
        s
    };
    let bc_code = |b: &crate::solver2d::Bc2d| -> (i32, [f64; 5]) {
        use crate::solver2d::Bc2d::*;
        match b {
            Transmissive | SupersonicOutflow => (0, [0.0; 5]),
            SupersonicInflow { rho, u, v, p, .. } => {
                let ein = crate::eqair::energy_from_pressure(&[*rho], &[*p])
                    .ok()
                    .and_then(|v| v.first().copied())
                    .unwrap_or(0.0);
                (1, [*rho, *u, *v, *p, ein])
            }
            SlipWall => (3, [0.0; 5]),
            NoSlipWall => (4, [0.0; 5]),
            ProfileInflow { .. } => (1, [0.0; 5]),
            // the reservoir inflow expands to the edge cell's own closure
            // value, so the ghost follows the march. the payload carries
            // the reservoir's stagnation state.
            ReservoirInflow {
                pt,
                tt,
                gamma,
                gas_const,
            } => (5, [*pt, *tt, *gamma, *gas_const, 0.0]),
            ReservoirInflowRealGas { .. } | SubsonicOutflow { .. } => (0, [0.0; 5]),
        }
    };
    let (bw, bvw) = bc_code(&bc.west);
    let (be, bve) = bc_code(&bc.east);
    let (bs, bvs) = bc_code(&bc.south);
    let (bn, bvn) = bc_code(&bc.north);
    let _ = (bvw, bve, bvs, bvn);
    let bc_vals = [bvw, bve, bvs, bvn].concat();

    let dt_cap = final_time;
    let mut t: f64 = 0.0;
    let mut steps: usize = 0;
    let mut dt_last: f64 = 0.0;
    let wall_start = std::time::Instant::now();
    let mut ierr: i32 = 0;
    let mut rho2 = vec![0.0f64; rho_l.len()];
    let mut mx2 = vec![0.0f64; mx_l.len()];
    let mut my2 = vec![0.0f64; my_l.len()];
    let mut e2 = vec![0.0f64; e_l.len()];
    let mut ev2 = vec![0.0f64; ev_l.len()];

    while t < final_time && steps < max_steps {
        let mut dt: f64 = 0.0;
        unsafe {
            nfor_mpi_step_2t(
                rho_l.as_ptr(),
                mx_l.as_ptr(),
                my_l.as_ptr(),
                e_l.as_ptr(),
                ev_l.as_ptr(),
                rho_l.len() as i32,
                nx_local as i32,
                g.ny as i32,
                g.dx,
                g.dy,
                1.4,
                cfl,
                dt_cap,
                bw,
                be,
                bs,
                bn,
                bc_vals.as_ptr(),
                solid_i32.as_ptr(),
                rho2.as_mut_ptr(),
                mx2.as_mut_ptr(),
                my2.as_mut_ptr(),
                e2.as_mut_ptr(),
                ev2.as_mut_ptr(),
                &mut dt,
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        std::mem::swap(&mut rho_l, &mut rho2);
        std::mem::swap(&mut mx_l, &mut mx2);
        std::mem::swap(&mut my_l, &mut my2);
        std::mem::swap(&mut e_l, &mut e2);
        std::mem::swap(&mut ev_l, &mut ev2);
        t += dt;
        dt_last = dt;
        steps += 1;
    }
    let wall = wall_start.elapsed().as_secs_f64();

    let mut gathered = vec![0.0f64; 4 * n];
    unsafe {
        nfor_mpi_gather(
            rho_l.as_ptr(),
            mx_l.as_ptr(),
            my_l.as_ptr(),
            e_l.as_ptr(),
            rho_l.len() as i32,
            g.nx as i32,
            g.ny as i32,
            gathered.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    let mut gathered_ev = gather_fields_mpi(&ev_l, 1, ev_l.len(), g.nx, g.ny)?;
    // rank 0 assembled the global plane; broadcast it so every rank marches
    // the next chunk on the same vibrational field.
    mpi_bcast_field(&mut gathered_ev)?;
    let ev_out = Some(gathered_ev);
    let state = if rank == 0 {
        let mut st = ConservedState2d {
            rho: vec![0.0; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for k in 0..n {
            st.rho[k] = gathered[k * 4];
            st.mx[k] = gathered[k * 4 + 1];
            st.my[k] = gathered[k * 4 + 2];
            st.e[k] = gathered[k * 4 + 3];
        }
        Some(st)
    } else {
        None
    };
    Ok((
        MpiMarchResult {
            state,
            steps,
            time: t,
            wall,
            dt_last,
        },
        ev_out,
    ))
}

/// the mpi-native perfect-gas two-temperature (park2t) march: the perfect-gas
/// heun step through the fortran core, then the 2t substep advancing the e_v
/// plane on the post-march state. only ThermoModel::Perfect is accepted.
#[allow(clippy::too_many_arguments)]
pub fn march_pg2t2d_mpi(
    state0: &ConservedState2d,
    ev0: &[f64],
    g: &Grid2d,
    model: ThermoModel,
    bc: &Boundaries2d,
    cfl: f64,
    final_time: f64,
    max_steps: usize,
    solid: &[bool],
) -> Result<(MpiMarchResult, Option<Vec<f64>>), Error> {
    let gamma = match model {
        ThermoModel::Perfect { gamma } => gamma,
        _ => return Err(Error::InvalidArgs),
    };
    let n = g.nx * g.ny;
    if ev0.len() != n || solid.len() != n || state0.rho.len() != n {
        return Err(Error::InvalidArgs);
    }
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let nx_local = nx_local_i as usize;
    let nl = nx_local * g.ny;

    let mut rho_l = vec![0.0f64; nl];
    let mut mx_l = vec![0.0f64; nl];
    let mut my_l = vec![0.0f64; nl];
    let mut e_l = vec![0.0f64; nl];
    let mut ev_l = vec![0.0f64; nl];
    for j in 0..g.ny {
        for i in 0..nx_local {
            let k_src = j * g.nx + i0 as usize + i;
            let k_dst = j * nx_local + i;
            rho_l[k_dst] = state0.rho[k_src];
            mx_l[k_dst] = state0.mx[k_src];
            my_l[k_dst] = state0.my[k_src];
            e_l[k_dst] = state0.e[k_src];
            ev_l[k_dst] = ev0[k_src];
        }
    }
    let solid_i32: Vec<i32> = {
        let mut s = vec![0i32; nl];
        for j in 0..g.ny {
            for i in 0..nx_local {
                s[j * nx_local + i] = solid[j * g.nx + i0 as usize + i] as i32;
            }
        }
        s
    };
    // perfect gas reconstructs p at faces, so the inflow imposes the
    // primitive quartet; slot 5 (internal energy) is unused by the pg lane.
    let bc_code = |b: &crate::solver2d::Bc2d| -> (i32, [f64; 5]) {
        use crate::solver2d::Bc2d::*;
        match b {
            Transmissive | SupersonicOutflow => (0, [0.0; 5]),
            SupersonicInflow { rho, u, v, p, .. } => (1, [*rho, *u, *v, *p, 0.0]),
            SlipWall => (3, [0.0; 5]),
            NoSlipWall => (4, [0.0; 5]),
            ProfileInflow { .. } => (1, [0.0; 5]),
            // the reservoir inflow expands to the edge cell's own
            // pressure, so the ghost follows the march. the payload
            // carries the reservoir's stagnation state.
            ReservoirInflow {
                pt,
                tt,
                gamma,
                gas_const,
            } => (5, [*pt, *tt, *gamma, *gas_const, 0.0]),
            ReservoirInflowRealGas { .. } | SubsonicOutflow { .. } => (0, [0.0; 5]),
        }
    };
    let (bw, bvw) = bc_code(&bc.west);
    let (be, bve) = bc_code(&bc.east);
    let (bs, bvs) = bc_code(&bc.south);
    let (bn, bvn) = bc_code(&bc.north);
    let bc_vals = [bvw, bve, bvs, bvn].concat();

    let dt_cap = final_time;
    let mut t: f64 = 0.0;
    let mut steps: usize = 0;
    let mut dt_last: f64 = 0.0;
    let wall_start = std::time::Instant::now();
    let mut ierr: i32 = 0;
    let mut rho2 = vec![0.0f64; nl];
    let mut mx2 = vec![0.0f64; nl];
    let mut my2 = vec![0.0f64; nl];
    let mut e2 = vec![0.0f64; nl];
    let mut ev2 = vec![0.0f64; nl];

    while t < final_time && steps < max_steps {
        let mut dt: f64 = 0.0;
        unsafe {
            nfor_mpi_step_pg2t(
                rho_l.as_ptr(),
                mx_l.as_ptr(),
                my_l.as_ptr(),
                e_l.as_ptr(),
                ev_l.as_ptr(),
                nl as i32,
                nx_local as i32,
                g.ny as i32,
                g.dx,
                g.dy,
                gamma,
                cfl,
                dt_cap,
                bw,
                be,
                bs,
                bn,
                bc_vals.as_ptr(),
                solid_i32.as_ptr(),
                rho2.as_mut_ptr(),
                mx2.as_mut_ptr(),
                my2.as_mut_ptr(),
                e2.as_mut_ptr(),
                ev2.as_mut_ptr(),
                &mut dt,
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        std::mem::swap(&mut rho_l, &mut rho2);
        std::mem::swap(&mut mx_l, &mut mx2);
        std::mem::swap(&mut my_l, &mut my2);
        std::mem::swap(&mut e_l, &mut e2);
        std::mem::swap(&mut ev_l, &mut ev2);
        t += dt;
        dt_last = dt;
        steps += 1;
    }
    let wall = wall_start.elapsed().as_secs_f64();

    let mut gathered = vec![0.0f64; 4 * n];
    unsafe {
        nfor_mpi_gather(
            rho_l.as_ptr(),
            mx_l.as_ptr(),
            my_l.as_ptr(),
            e_l.as_ptr(),
            nl as i32,
            g.nx as i32,
            g.ny as i32,
            gathered.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    let mut gathered_ev = gather_fields_mpi(&ev_l, 1, nl, g.nx, g.ny)?;
    mpi_bcast_field(&mut gathered_ev)?;
    let ev_out = Some(gathered_ev);
    let state = if rank == 0 {
        let mut st = ConservedState2d {
            rho: vec![0.0; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for k in 0..n {
            st.rho[k] = gathered[k * 4];
            st.mx[k] = gathered[k * 4 + 1];
            st.my[k] = gathered[k * 4 + 2];
            st.e[k] = gathered[k * 4 + 3];
        }
        Some(st)
    } else {
        None
    };
    Ok((
        MpiMarchResult {
            state,
            steps,
            time: t,
            wall,
            dt_last,
        },
        ev_out,
    ))
}

/// the boundary codes and imposed states for the plain perfect-gas
/// planar lane, in the side order the fortran surface reads: west,
/// east, south, north.
///
/// code 5 is the reservoir inflow. it carries the reservoir state in
/// the side's payload slots: (pt, tt, gamma, gas_const) in 1..4, with
/// slot 5 unused. the fortran kernel expands the reservoir to the
/// edge cell's own pressure, so the ghost follows the state.
pub fn perfect_boundary_codes(bc: &Boundaries2d) -> ([i32; 4], [[f64; 5]; 4]) {
    use crate::solver2d::Bc2d::*;
    let one = |b: &crate::solver2d::Bc2d| -> (i32, [f64; 5]) {
        match b {
            Transmissive | SupersonicOutflow => (0, [0.0; 5]),
            SupersonicInflow { rho, u, v, p, .. } => (1, [*rho, *u, *v, *p, 0.0]),
            SlipWall => (3, [0.0; 5]),
            NoSlipWall => (4, [0.0; 5]),
            ProfileInflow { .. } => (1, [0.0; 5]),
            SubsonicOutflow { .. } => (0, [0.0; 5]),
            ReservoirInflow {
                pt,
                tt,
                gamma,
                gas_const,
            } => (5, [*pt, *tt, *gamma, *gas_const, 0.0]),
            ReservoirInflowRealGas { .. } => (0, [0.0; 5]),
        }
    };
    let (bw, bvw) = one(&bc.west);
    let (be, bve) = one(&bc.east);
    let (bs, bvs) = one(&bc.south);
    let (bn, bvn) = one(&bc.north);
    ([bw, be, bs, bn], [bvw, bve, bvs, bvn])
}

/// the plain perfect-gas planar mpi march: the heun step over this
/// rank's slab, with the reservoir ghost rebuilt inside the kernel
/// from the current edge pressure.
///
/// the closure is the perfect-gas one, so the reconstructed variable
/// is the pressure and the lane's gamma is the boundary's own gamma.
#[allow(clippy::too_many_arguments)]
pub fn march_perfect2d_mpi(
    state0: &ConservedState2d,
    g: &Grid2d,
    model: ThermoModel,
    bc: &Boundaries2d,
    cfl: f64,
    final_time: f64,
    max_steps: usize,
    solid: &[bool],
) -> Result<MpiMarchResult, Error> {
    let gamma = match model {
        ThermoModel::Perfect { gamma } => gamma,
        _ => return Err(Error::InvalidArgs),
    };
    let n = g.nx * g.ny;
    if solid.len() != n || state0.rho.len() != n {
        return Err(Error::InvalidArgs);
    }
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let nx_local = nx_local_i as usize;
    let nl = nx_local * g.ny;

    let mut rho_l = vec![0.0f64; nl];
    let mut mx_l = vec![0.0f64; nl];
    let mut my_l = vec![0.0f64; nl];
    let mut e_l = vec![0.0f64; nl];
    for j in 0..g.ny {
        for i in 0..nx_local {
            let k_src = j * g.nx + i0 as usize + i;
            let k_dst = j * nx_local + i;
            rho_l[k_dst] = state0.rho[k_src];
            mx_l[k_dst] = state0.mx[k_src];
            my_l[k_dst] = state0.my[k_src];
            e_l[k_dst] = state0.e[k_src];
        }
    }
    let solid_i32: Vec<i32> = {
        let mut s = vec![0i32; nl];
        for j in 0..g.ny {
            for i in 0..nx_local {
                s[j * nx_local + i] = solid[j * g.nx + i0 as usize + i] as i32;
            }
        }
        s
    };
    let (codes, vals) = perfect_boundary_codes(bc);
    let [bw, be, bs, bn] = codes;
    let bc_vals = [vals[0], vals[1], vals[2], vals[3]].concat();

    let dt_cap = final_time;
    let mut t: f64 = 0.0;
    let mut steps: usize = 0;
    let mut dt_last: f64 = 0.0;
    let wall_start = std::time::Instant::now();
    let mut ierr: i32 = 0;
    let mut rho2 = vec![0.0f64; nl];
    let mut mx2 = vec![0.0f64; nl];
    let mut my2 = vec![0.0f64; nl];
    let mut e2 = vec![0.0f64; nl];

    while t < final_time && steps < max_steps {
        let mut dt: f64 = 0.0;
        unsafe {
            nfor_mpi_step_pg(
                rho_l.as_ptr(),
                mx_l.as_ptr(),
                my_l.as_ptr(),
                e_l.as_ptr(),
                nl as i32,
                nx_local as i32,
                g.ny as i32,
                g.dx,
                g.dy,
                gamma,
                cfl,
                dt_cap,
                bw,
                be,
                bs,
                bn,
                bc_vals.as_ptr(),
                solid_i32.as_ptr(),
                rho2.as_mut_ptr(),
                mx2.as_mut_ptr(),
                my2.as_mut_ptr(),
                e2.as_mut_ptr(),
                &mut dt,
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        std::mem::swap(&mut rho_l, &mut rho2);
        std::mem::swap(&mut mx_l, &mut mx2);
        std::mem::swap(&mut my_l, &mut my2);
        std::mem::swap(&mut e_l, &mut e2);
        t += dt;
        dt_last = dt;
        steps += 1;
    }
    let wall = wall_start.elapsed().as_secs_f64();

    let mut gathered = vec![0.0f64; 4 * n];
    unsafe {
        nfor_mpi_gather(
            rho_l.as_ptr(),
            mx_l.as_ptr(),
            my_l.as_ptr(),
            e_l.as_ptr(),
            nl as i32,
            g.nx as i32,
            g.ny as i32,
            gathered.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    let state = if rank == 0 {
        let mut st = ConservedState2d {
            rho: vec![0.0; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for k in 0..n {
            st.rho[k] = gathered[k * 4];
            st.mx[k] = gathered[k * 4 + 1];
            st.my[k] = gathered[k * 4 + 2];
            st.e[k] = gathered[k * 4 + 3];
        }
        Some(st)
    } else {
        None
    };
    Ok(MpiMarchResult {
        state,
        steps,
        time: t,
        wall,
        dt_last,
    })
}

/// the perfect-gas viscous planar mpi march: the euler/viscous heun
/// step over this rank's slab, with step-entry Sutherland viscosity
/// and the perfect-gas temperature closure.
#[allow(clippy::too_many_arguments)]
pub fn march_perfect_viscous2d_mpi(
    state0: &ConservedState2d,
    g: &Grid2d,
    model: ThermoModel,
    bc: &Boundaries2d,
    cfl: f64,
    final_time: f64,
    max_steps: usize,
    solid: &[bool],
    mu0: f64,
    pr: f64,
    wall_temperature: f64,
) -> Result<MpiMarchResult, Error> {
    let gamma = match model {
        ThermoModel::Perfect { gamma } => gamma,
        _ => return Err(Error::InvalidArgs),
    };
    let n = g.nx * g.ny;
    if solid.len() != n || state0.rho.len() != n {
        return Err(Error::InvalidArgs);
    }
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let nx_local = nx_local_i as usize;
    let nl = nx_local * g.ny;

    let mut rho_l = vec![0.0f64; nl];
    let mut mx_l = vec![0.0f64; nl];
    let mut my_l = vec![0.0f64; nl];
    let mut e_l = vec![0.0f64; nl];
    for j in 0..g.ny {
        for i in 0..nx_local {
            let k_src = j * g.nx + i0 as usize + i;
            let k_dst = j * nx_local + i;
            rho_l[k_dst] = state0.rho[k_src];
            mx_l[k_dst] = state0.mx[k_src];
            my_l[k_dst] = state0.my[k_src];
            e_l[k_dst] = state0.e[k_src];
        }
    }
    let solid_i32: Vec<i32> = {
        let mut s = vec![0i32; nl];
        for j in 0..g.ny {
            for i in 0..nx_local {
                s[j * nx_local + i] = solid[j * g.nx + i0 as usize + i] as i32;
            }
        }
        s
    };
    let (codes, vals) = perfect_boundary_codes(bc);
    let [bw, be, bs, bn] = codes;
    let bc_vals = [vals[0], vals[1], vals[2], vals[3]].concat();

    let dt_cap = final_time;
    let mut t: f64 = 0.0;
    let mut steps: usize = 0;
    let mut dt_last: f64 = 0.0;
    let wall_start = std::time::Instant::now();
    let mut ierr: i32 = 0;
    let mut rho2 = vec![0.0f64; nl];
    let mut mx2 = vec![0.0f64; nl];
    let mut my2 = vec![0.0f64; nl];
    let mut e2 = vec![0.0f64; nl];

    while t < final_time && steps < max_steps {
        let mut dt: f64 = 0.0;
        unsafe {
            nfor_mpi_step_pg_visc(
                rho_l.as_ptr(),
                mx_l.as_ptr(),
                my_l.as_ptr(),
                e_l.as_ptr(),
                nl as i32,
                nx_local as i32,
                g.ny as i32,
                g.dx,
                g.dy,
                gamma,
                cfl,
                dt_cap,
                bw,
                be,
                bs,
                bn,
                bc_vals.as_ptr(),
                solid_i32.as_ptr(),
                mu0,
                273.15,
                110.4,
                pr,
                wall_temperature,
                rho2.as_mut_ptr(),
                mx2.as_mut_ptr(),
                my2.as_mut_ptr(),
                e2.as_mut_ptr(),
                &mut dt,
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        std::mem::swap(&mut rho_l, &mut rho2);
        std::mem::swap(&mut mx_l, &mut mx2);
        std::mem::swap(&mut my_l, &mut my2);
        std::mem::swap(&mut e_l, &mut e2);
        t += dt;
        dt_last = dt;
        steps += 1;
    }
    let wall = wall_start.elapsed().as_secs_f64();

    let mut gathered = vec![0.0f64; 4 * n];
    unsafe {
        nfor_mpi_gather(
            rho_l.as_ptr(),
            mx_l.as_ptr(),
            my_l.as_ptr(),
            e_l.as_ptr(),
            nl as i32,
            g.nx as i32,
            g.ny as i32,
            gathered.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    let state = if rank == 0 {
        let mut st = ConservedState2d {
            rho: vec![0.0; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for k in 0..n {
            st.rho[k] = gathered[k * 4];
            st.mx[k] = gathered[k * 4 + 1];
            st.my[k] = gathered[k * 4 + 2];
            st.e[k] = gathered[k * 4 + 3];
        }
        Some(st)
    } else {
        None
    };
    Ok(MpiMarchResult {
        state,
        steps,
        time: t,
        wall,
        dt_last,
    })
}

/// the perfect-gas coupled sa mpi march: one coupled heun step per call
/// through the fortran core. nu_tilde and the wall distance travel with
/// the state, and the gathered nu_tilde returns alongside the state on
/// rank 0.
#[allow(clippy::too_many_arguments)]
pub fn march_perfect_rans2d_mpi(
    state0: &ConservedState2d,
    turb0: &crate::turb2d::TurbState,
    g: &Grid2d,
    model: ThermoModel,
    bc: &Boundaries2d,
    cfl: f64,
    max_steps: usize,
    solid: &[bool],
    mu0: f64,
    pr: f64,
    pr_t: f64,
    wall_temperature: f64,
) -> Result<(MpiMarchResult, Option<Vec<f64>>), Error> {
    let gamma = match model {
        ThermoModel::Perfect { gamma } => gamma,
        _ => return Err(Error::InvalidArgs),
    };
    let n = g.nx * g.ny;
    if solid.len() != n || state0.rho.len() != n || turb0.nu_tilde.len() != n || turb0.d.len() != n
    {
        return Err(Error::InvalidArgs);
    }
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let nx_local = nx_local_i as usize;
    let nl = nx_local * g.ny;

    let mut rho_l = vec![0.0f64; nl];
    let mut mx_l = vec![0.0f64; nl];
    let mut my_l = vec![0.0f64; nl];
    let mut e_l = vec![0.0f64; nl];
    let mut nt_l = vec![0.0f64; nl];
    let mut d_l = vec![0.0f64; nl];
    for j in 0..g.ny {
        for i in 0..nx_local {
            let k_src = j * g.nx + i0 as usize + i;
            let k_dst = j * nx_local + i;
            rho_l[k_dst] = state0.rho[k_src];
            mx_l[k_dst] = state0.mx[k_src];
            my_l[k_dst] = state0.my[k_src];
            e_l[k_dst] = state0.e[k_src];
            nt_l[k_dst] = turb0.nu_tilde[k_src];
            d_l[k_dst] = turb0.d[k_src];
        }
    }
    let solid_i32: Vec<i32> = {
        let mut s = vec![0i32; nl];
        for j in 0..g.ny {
            for i in 0..nx_local {
                s[j * nx_local + i] = solid[j * g.nx + i0 as usize + i] as i32;
            }
        }
        s
    };
    let (codes, vals) = perfect_boundary_codes(bc);
    let [bw, be, bs, bn] = codes;
    let bc_vals = [vals[0], vals[1], vals[2], vals[3]].concat();

    let sa = turb0.params;
    let mut t: f64 = 0.0;
    let mut steps: usize = 0;
    let mut dt_last: f64 = 0.0;
    let wall_start = std::time::Instant::now();
    let mut ierr: i32 = 0;
    let mut rho2 = vec![0.0f64; nl];
    let mut mx2 = vec![0.0f64; nl];
    let mut my2 = vec![0.0f64; nl];
    let mut e2 = vec![0.0f64; nl];
    let mut nt2 = vec![0.0f64; nl];

    while steps < max_steps {
        // the sa diffusivity cap is global, and the fortran step reduces
        // it over the ranks itself. passing a local cap here would only
        // be safe while the local value stays looser than the global
        // one, so the cap is left non-binding here and the fortran side
        // owns it.
        let mut dt: f64 = 0.0;
        unsafe {
            nfor_mpi_step_pg_sa(
                rho_l.as_ptr(),
                mx_l.as_ptr(),
                my_l.as_ptr(),
                e_l.as_ptr(),
                nt_l.as_ptr(),
                d_l.as_ptr(),
                nl as i32,
                nx_local as i32,
                g.ny as i32,
                g.dx,
                g.dy,
                gamma,
                cfl,
                f64::INFINITY,
                bw,
                be,
                bs,
                bn,
                bc_vals.as_ptr(),
                solid_i32.as_ptr(),
                mu0,
                273.15,
                110.4,
                pr,
                pr_t,
                wall_temperature,
                sa.nu_tilde_inf,
                rho2.as_mut_ptr(),
                mx2.as_mut_ptr(),
                my2.as_mut_ptr(),
                e2.as_mut_ptr(),
                nt2.as_mut_ptr(),
                &mut dt,
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        std::mem::swap(&mut rho_l, &mut rho2);
        std::mem::swap(&mut mx_l, &mut mx2);
        std::mem::swap(&mut my_l, &mut my2);
        std::mem::swap(&mut e_l, &mut e2);
        std::mem::swap(&mut nt_l, &mut nt2);
        t += dt;
        dt_last = dt;
        steps += 1;
    }
    let wall = wall_start.elapsed().as_secs_f64();

    // gather state + nu_tilde
    let mut gathered = vec![0.0f64; 4 * n];
    let mut gathered_nt = vec![0.0f64; n];
    unsafe {
        nfor_mpi_gather(
            rho_l.as_ptr(),
            mx_l.as_ptr(),
            my_l.as_ptr(),
            e_l.as_ptr(),
            nl as i32,
            g.nx as i32,
            g.ny as i32,
            gathered.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    unsafe {
        nfor_mpi_gather_nt(
            nt_l.as_ptr(),
            nt_l.len() as i32,
            g.nx as i32,
            g.ny as i32,
            gathered_nt.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    // rank 0 assembled the global plane; every rank marches on the same
    // turbulence field, so the plane travels to all of them. without this
    // the non-root ranks re-carve the next chunk from the seed value.
    mpi_bcast_field(&mut gathered_nt)?;
    let nt_out = Some(gathered_nt);
    let state = if rank == 0 {
        let mut st = ConservedState2d {
            rho: vec![0.0; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for k in 0..n {
            st.rho[k] = gathered[k * 4];
            st.mx[k] = gathered[k * 4 + 1];
            st.my[k] = gathered[k * 4 + 2];
            st.e[k] = gathered[k * 4 + 3];
        }
        Some(st)
    } else {
        None
    };
    Ok((
        MpiMarchResult {
            state,
            steps,
            time: t,
            wall,
            dt_last,
        },
        nt_out,
    ))
}

/// the boundary codes and imposed states for the park5 march, in the
/// side order the fortran surface reads: west, east, south, north.
pub fn park5_boundary_codes(bc: &Boundaries2d, y_fill: &[f64]) -> ([i32; 4], [[f64; 5]; 4]) {
    let (bw, bvw) = park5_bc(&bc.west, y_fill);
    let (be, bve) = park5_bc(&bc.east, y_fill);
    let (bs, bvs) = park5_bc(&bc.south, y_fill);
    let (bn, bvn) = park5_bc(&bc.north, y_fill);
    ([bw, be, bs, bn], [bvw, bve, bvs, bvn])
}

/// the mpi-native five-species park5 march result.
///
/// rank 0 holds the gathered full-domain state and the gathered species
/// planes; the other ranks hold `None` for both.
pub struct MpiPark5Result {
    /// rank 0 only: the gathered conserved state, full domain, row-major.
    pub state: Option<ConservedState2d>,
    /// rank 0 only: the five species planes, full domain, row-major.
    pub planes: Option<Vec<Vec<f64>>>,
    pub steps: usize,
    pub time: f64,
    pub wall: f64,
    pub dt_last: f64,
}

/// invert the park5 closure for the internal energy per mass that carries
/// the requested pressure at the given density and composition.
///
/// the closure's pressure rises with the internal energy, so a bracketing
/// bisection converges on the unique physical root.
fn park5_internal_energy_for_pressure(rho: f64, p: f64, y: &[f64]) -> f64 {
    // the closure is a batch kernel owned by the fortran core. the
    // inversion walks a batch of trial energies through it, so the
    // inflow's thermodynamics come from the same implementation the
    // march uses.
    let one = vec![rho];
    let plane: Vec<Vec<f64>> = (0..crate::park::NS).map(|s| vec![y[s]]).collect();
    let mut lo = 0.0f64;
    let mut hi = 1.0e6f64;
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        let fields =
            crate::species_fortran::closure(&one, &[mid], &plane).expect("fortran park5 closure");
        if fields.p[0] < p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// the boundary prescription for the park5 march: the code and the
/// imposed state per side.
///
/// the imposed state is `[density, u, v, pressure, internal energy]`; the
/// fortran side reads the internal energy when the side is an inflow.
/// the internal energy comes from inverting the park5 closure at the
/// requested pressure, so an inflow's thermodynamics stay consistent
/// with the species it carries.
#[allow(clippy::too_many_arguments)]
pub fn park5_bc(b: &crate::solver2d::Bc2d, y_fill: &[f64]) -> (i32, [f64; 5]) {
    use crate::solver2d::Bc2d::*;
    match b {
        SupersonicInflow { rho, u, v, p, .. } => {
            let e_int = park5_internal_energy_for_pressure(*rho, *p, y_fill);
            (1, [*rho, *u, *v, *p, e_int])
        }
        SlipWall => (3, [0.0; 5]),
        NoSlipWall => (4, [0.0; 5]),
        // the transmissive, outflow and reservoir prescriptions all leave
        // the ghost copying its neighbour, which is the code 0 path.
        Transmissive
        | SupersonicOutflow
        | ProfileInflow { .. }
        | ReservoirInflow { .. }
        | ReservoirInflowRealGas { .. }
        | SubsonicOutflow { .. } => (0, [0.0; 5]),
    }
}

/// the mpi-native five-species park5 march: the fortran core advances the
/// conserved four and the five composition planes on an x-slab
/// decomposition, exchanging the two-deep halo at the seams.
///
/// the caller owns the orchestration: the slab carve, the boundary
/// translation and the gather all happen here, the physics happens in the
/// fortran module.
#[allow(clippy::too_many_arguments)]
pub fn march_park5_2d_mpi(
    state0: &ConservedState2d,
    planes0: &[Vec<f64>],
    g: &Grid2d,
    bc: &Boundaries2d,
    cfl: f64,
    final_time: f64,
    max_steps: usize,
    y_fill: &[f64],
) -> Result<MpiPark5Result, Error> {
    march_park5_2d_mpi_geom(
        state0, planes0, g, bc, cfl, final_time, max_steps, y_fill, 0, 0,
    )
}

/// the geometry-selecting twin: `geom != 0` runs the annular update
/// (r-weighted radial divergence and the p/rc source), `geom == 0`
/// keeps the planar path byte-identical to the original lane. `visc != 0`
/// layers the laminar viscous pass on top; planar only.
#[allow(clippy::too_many_arguments)]
pub fn march_park5_2d_mpi_geom(
    state0: &ConservedState2d,
    planes0: &[Vec<f64>],
    g: &Grid2d,
    bc: &Boundaries2d,
    cfl: f64,
    final_time: f64,
    max_steps: usize,
    y_fill: &[f64],
    geom: i32,
    visc: i32,
) -> Result<MpiPark5Result, Error> {
    // legacy callers carry no body: an empty mask and an adiabatic wall
    // reproduce the pre-body bit stream exactly.
    march_park5_2d_mpi_body(
        state0,
        planes0,
        g,
        bc,
        cfl,
        final_time,
        max_steps,
        y_fill,
        geom,
        visc,
        &[],
        0.0,
    )
}

/// the body-aware twin: `solid` is the immersed-body mask over the GLOBAL
/// grid, row-major (nonzero = solid), and `tw` the body wall temperature
/// (<= 0 = adiabatic). an empty slice selects the body-free path, which is
/// bit-identical to [`march_park5_2d_mpi_geom`]. planar grids only: an
/// annular request with any solid cell is refused, mirroring err = 3.
#[allow(clippy::too_many_arguments)]
pub fn march_park5_2d_mpi_body(
    state0: &ConservedState2d,
    planes0: &[Vec<f64>],
    g: &Grid2d,
    bc: &Boundaries2d,
    cfl: f64,
    final_time: f64,
    max_steps: usize,
    y_fill: &[f64],
    geom: i32,
    visc: i32,
    solid: &[i32],
    tw: f64,
) -> Result<MpiPark5Result, Error> {
    let ns = crate::park::NS;
    let n = g.nx * g.ny;
    if planes0.len() < ns
        || planes0.iter().any(|pl| pl.len() != n)
        || y_fill.len() < ns
        || state0.rho.len() != n
        || (!solid.is_empty() && solid.len() < n)
    {
        return Err(Error::InvalidArgs);
    }
    if geom != 0 && solid.iter().any(|&s| s != 0) {
        // annular + immersed body stays refused, same code as the kernel.
        return Err(Error::InvalidArgs);
    }
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let nx_local = nx_local_i as usize;
    let nl = nx_local * g.ny;

    // the slab's conserved state and its species planes.
    let mut rho_l = vec![0.0f64; nl];
    let mut mx_l = vec![0.0f64; nl];
    let mut my_l = vec![0.0f64; nl];
    let mut e_l = vec![0.0f64; nl];
    let mut ys_l = vec![0.0f64; ns * nl];
    // the slab's slice of the global body mask; empty means body-free.
    let empty_mask;
    let solid_g: &[i32] = if solid.is_empty() {
        empty_mask = vec![0i32; n];
        &empty_mask
    } else {
        solid
    };
    for j in 0..g.ny {
        for i in 0..nx_local {
            let src = j * g.nx + i0 as usize + i;
            let dst = j * nx_local + i;
            rho_l[dst] = state0.rho[src];
            mx_l[dst] = state0.mx[src];
            my_l[dst] = state0.my[src];
            e_l[dst] = state0.e[src];
            for s in 0..ns {
                ys_l[s * nl + dst] = planes0[s][src];
            }
        }
    }
    // the slab's own cell widths, taken from the global axis.
    let dxs_l: Vec<f64> = g.dxs[i0 as usize..i0 as usize + nx_local].to_vec();
    // global x-coordinate of the slab's west face, accumulated strictly
    // left-to-right over the full row so it rounds bit-identical to the
    // serial oracle's own coordinate chain.
    let x0off: f64 = g.dxs[..i0 as usize].iter().fold(0.0f64, |a, &b| a + b);

    let (codes, sides) = park5_boundary_codes(bc, y_fill);
    let (bw, be, bs, bn) = (codes[0], codes[1], codes[2], codes[3]);
    let bc_vals = sides.concat();
    let y_fill_arr: Vec<f64> = y_fill[..ns].to_vec();

    let mut rho2 = vec![0.0f64; nl];
    let mut mx2 = vec![0.0f64; nl];
    let mut my2 = vec![0.0f64; nl];
    let mut e2 = vec![0.0f64; nl];
    let mut ys2 = vec![0.0f64; ns * nl];

    let mut t = 0.0f64;
    let mut steps = 0usize;
    let mut dt_last = 0.0f64;
    let wall_start = std::time::Instant::now();
    while t < final_time && steps < max_steps {
        let mut dt: f64 = 0.0;
        let mut ierr: i32 = 0;
        unsafe {
            nfor_mpipark5_march(
                g.nx as i32,
                g.ny as i32,
                rho_l.as_ptr(),
                mx_l.as_ptr(),
                my_l.as_ptr(),
                e_l.as_ptr(),
                ys_l.as_ptr(),
                dxs_l.as_ptr(),
                g.dys.as_ptr(),
                g.faces_y.as_ptr(),
                geom,
                visc,
                cfl,
                bw,
                be,
                bs,
                bn,
                bc_vals.as_ptr(),
                y_fill_arr.as_ptr(),
                solid_g.as_ptr(),
                tw,
                x0off,
                rho2.as_mut_ptr(),
                mx2.as_mut_ptr(),
                my2.as_mut_ptr(),
                e2.as_mut_ptr(),
                ys2.as_mut_ptr(),
                &mut dt,
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        std::mem::swap(&mut rho_l, &mut rho2);
        std::mem::swap(&mut mx_l, &mut mx2);
        std::mem::swap(&mut my_l, &mut my2);
        std::mem::swap(&mut e_l, &mut e2);
        std::mem::swap(&mut ys_l, &mut ys2);
        t += dt;
        dt_last = dt;
        steps += 1;
    }
    let wall = wall_start.elapsed().as_secs_f64();

    // gather the conserved four and the species planes to rank 0.
    let mut g4 = vec![0.0f64; 4 * n];
    let mut ierr: i32 = 0;
    unsafe {
        nfor_mpi_gather(
            rho_l.as_ptr(),
            mx_l.as_ptr(),
            my_l.as_ptr(),
            e_l.as_ptr(),
            nl as i32,
            g.nx as i32,
            g.ny as i32,
            g4.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    let gy = gather_fields_mpi(&ys_l, ns, nl, g.nx, g.ny)?;

    let (state, planes) = if rank == 0 {
        let mut st = ConservedState2d {
            rho: vec![0.0; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for k in 0..n {
            st.rho[k] = g4[k * 4];
            st.mx[k] = g4[k * 4 + 1];
            st.my[k] = g4[k * 4 + 2];
            st.e[k] = g4[k * 4 + 3];
        }
        let pls: Vec<Vec<f64>> = (0..ns).map(|s| gy[s * n..(s + 1) * n].to_vec()).collect();
        (Some(st), Some(pls))
    } else {
        (None, None)
    };
    Ok(MpiPark5Result {
        state,
        planes,
        steps,
        time: t,
        wall,
        dt_last,
    })
}

#[derive(Debug)]
pub struct MpiCombResult {
    pub state: Option<ConservedState2d>,
    pub planes: Option<Vec<Vec<f64>>>,
    pub steps: usize,
    pub time: f64,
    pub dt_last: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn march_comb_2d_mpi(
    state0: &ConservedState2d,
    planes0: &[Vec<f64>],
    g: &crate::grid2d::Grid2d,
    bc: &Boundaries2d,
    cfl: f64,
    final_time: f64,
    max_steps: usize,
    y_fill: &[f64],
    react: bool,
) -> Result<MpiCombResult, Error> {
    const NS: usize = 9;
    let n = g.nx * g.ny;
    if planes0.len() < NS
        || planes0.iter().any(|pl| pl.len() != n)
        || y_fill.len() < NS
        || state0.rho.len() != n
    {
        return Err(Error::InvalidArgs);
    }
    MpiSession::new()?;
    let (_rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let nx_local = nx_local_i as usize;
    let nl = nx_local * g.ny;
    let mut rho_l = vec![0.0f64; nl];
    let mut mx_l = vec![0.0f64; nl];
    let mut my_l = vec![0.0f64; nl];
    let mut e_l = vec![0.0f64; nl];
    let mut ys_l = vec![0.0f64; NS * nl];
    for j in 0..g.ny {
        for i in 0..nx_local {
            let src = j * g.nx + i0 as usize + i;
            let dst = j * nx_local + i;
            rho_l[dst] = state0.rho[src];
            mx_l[dst] = state0.mx[src];
            my_l[dst] = state0.my[src];
            e_l[dst] = state0.e[src];
            for s in 0..NS {
                ys_l[s * nl + dst] = planes0[s][src];
            }
        }
    }
    let dxs_l: Vec<f64> = g.dxs[i0 as usize..i0 as usize + nx_local].to_vec();
    let zero_fill = [0.0f64; 5];
    let (codes, sides) = park5_boundary_codes(bc, &zero_fill);
    let (bw, be, bs, bn) = (codes[0], codes[1], codes[2], codes[3]);
    let bc_vals = sides.concat();
    let y_fill_arr: Vec<f64> = y_fill[..NS].to_vec();
    let mut rho2 = vec![0.0f64; nl];
    let mut mx2 = vec![0.0f64; nl];
    let mut my2 = vec![0.0f64; nl];
    let mut e2 = vec![0.0f64; nl];
    let mut ys2 = vec![0.0f64; NS * nl];
    let mut t = 0.0f64;
    let mut steps = 0usize;
    let mut dt_last = 0.0f64;
    while t < final_time && steps < max_steps {
        let mut dt: f64 = 0.0;
        let mut ierr: i32 = 0;
        unsafe {
            nfor_mpicomb_march(
                g.nx as i32,
                g.ny as i32,
                rho_l.as_ptr(),
                mx_l.as_ptr(),
                my_l.as_ptr(),
                e_l.as_ptr(),
                ys_l.as_ptr(),
                dxs_l.as_ptr(),
                g.dys.as_ptr(),
                g.faces_y.as_ptr(),
                cfl,
                if react { 1 } else { 0 },
                bw,
                be,
                bs,
                bn,
                bc_vals.as_ptr(),
                y_fill_arr.as_ptr(),
                rho2.as_mut_ptr(),
                mx2.as_mut_ptr(),
                my2.as_mut_ptr(),
                e2.as_mut_ptr(),
                ys2.as_mut_ptr(),
                &mut dt,
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        std::mem::swap(&mut rho_l, &mut rho2);
        std::mem::swap(&mut mx_l, &mut mx2);
        std::mem::swap(&mut my_l, &mut my2);
        std::mem::swap(&mut e_l, &mut e2);
        std::mem::swap(&mut ys_l, &mut ys2);
        t += dt;
        dt_last = dt;
        steps += 1;
    }
    let rank = mpipark5_rank()?;
    let mut gy = vec![0.0f64; NS * n];
    let mut ierr = 0i32;
    unsafe {
        nfor_mpi_gather_nf(
            ys_l.as_ptr(),
            NS as i32,
            nl as i32,
            g.nx as i32,
            g.ny as i32,
            gy.as_mut_ptr(),
            &mut ierr,
        );
    }
    let mut g4 = vec![0.0f64; 4 * n];
    let four = [
        rho_l.as_slice(),
        mx_l.as_slice(),
        my_l.as_slice(),
        e_l.as_slice(),
    ];
    for f in 0..4 {
        let mut tmp = vec![0.0f64; n];
        unsafe {
            nfor_mpi_gather_nf(
                four[f].as_ptr(),
                1,
                nl as i32,
                g.nx as i32,
                g.ny as i32,
                tmp.as_mut_ptr(),
                &mut ierr,
            );
        }
        g4[f * n..(f + 1) * n].copy_from_slice(&tmp);
    }
    let (state, planes) = if rank == 0 {
        let mut st = ConservedState2d {
            rho: vec![0.0; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for k in 0..n {
            st.rho[k] = g4[k];
            st.mx[k] = g4[n + k];
            st.my[k] = g4[2 * n + k];
            st.e[k] = g4[3 * n + k];
        }
        let pls: Vec<Vec<f64>> = (0..NS).map(|s| gy[s * n..(s + 1) * n].to_vec()).collect();
        (Some(st), Some(pls))
    } else {
        (None, None)
    };
    Ok(MpiCombResult {
        state,
        planes,
        steps,
        time: t,
        dt_last,
    })
}

/// whether this process was launched under an mpi launcher (env-only probe;
/// never initializes mpi).
///
/// a world size of one still counts as launched: the launcher sets
/// `OMPI_COMM_WORLD_SIZE=1` and the rank/launcher environment, and the
/// fortran lane has to run at np=1 as well, or np=1 would silently march a
/// different code than np=2..4 and the rank-count comparison would be
/// comparing rust against fortran instead of fortran against fortran.
pub fn mpi_launched() -> bool {
    if std::env::var("NFOR_MPI").ok().as_deref() == Some("1") {
        return true;
    }
    // the launcher sets these at every rank count, including np=1; a plain
    // launch sets none of them.
    std::env::var("OMPI_COMM_WORLD_SIZE").is_ok()
        || std::env::var("OMPI_COMM_WORLD_RANK").is_ok()
        || std::env::var("PMIX_RANK").is_ok()
}

/// rank 0 owns output: writes happen there only. initializes the session
/// on first use (safe under mpirun; plain launches return 0/true).
pub fn mpi_rank() -> Result<usize, Error> {
    if !mpi_launched() {
        return Ok(0);
    }
    MpiSession::new()?;
    let mut rank: i32 = 0;
    unsafe { nfor_mpi_rank(&mut rank) };
    Ok(rank.max(0) as usize)
}

/// release the session before process exit: mpirun treats a missing
/// finalize as abnormal termination and exits nonzero even when every
/// rank's work succeeded. collective, idempotent, and a no-op when the
/// session never initialized.
pub fn mpi_shutdown() {
    static DONE: std::sync::Once = std::sync::Once::new();
    DONE.call_once(|| {
        if mpi_launched() && INITED.load(std::sync::atomic::Ordering::Acquire) {
            let mut ierr: i32 = 0;
            unsafe { nfor_mpi_finalize(&mut ierr) };
        }
    });
}

/// broadcast a plane of doubles from rank 0 to every rank. the rans lane
/// needs the assembled nu_tilde on every rank before it carves the next
/// chunk's slab, the same way the conserved state travels.
pub fn mpi_bcast_field(field: &mut [f64]) -> Result<(), Error> {
    MpiSession::new()?;
    let n = field.len();
    if n == 0 {
        return Ok(());
    }
    let mut ierr: i32 = 0;
    unsafe {
        nfor_mpi_bcast4(field.as_mut_ptr(), n as i32, &mut ierr);
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    Ok(())
}

/// chunked-body mode: rank 0 holds the projected full state; broadcast it
/// so every rank re-carves its slab from the same numbers.
pub fn mpi_bcast_state(st: &mut ConservedState2d) -> Result<(), Error> {
    MpiSession::new()?;
    let n = st.rho.len();
    let n4 = (4 * n) as i32;
    // one packed broadcast instead of four: four 32kib messages at the
    // ucx eager/rendezvous threshold corrupted neighbouring heap buffers
    // on this stack (openmpi 5.0.2).
    let mut buf: Vec<f64> = Vec::with_capacity(4 * n);
    let (r, mx, my, e) = (&st.rho, &st.mx, &st.my, &st.e);
    for k in 0..n {
        buf.push(r[k]);
        buf.push(mx[k]);
        buf.push(my[k]);
        buf.push(e[k]);
    }
    let mut ierr: i32 = 0;
    unsafe {
        nfor_mpi_bcast4(buf.as_mut_ptr(), n4, &mut ierr);
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    for k in 0..n {
        st.rho[k] = buf[4 * k];
        st.mx[k] = buf[4 * k + 1];
        st.my[k] = buf[4 * k + 2];
        st.e[k] = buf[4 * k + 3];
    }
    Ok(())
}

/// five-species carrier session on this rank: populates the mpipark5 slab
/// decomposition. mpi itself must already be up (via [`MpiSession::new`]).
#[allow(clippy::too_many_arguments)]
pub fn mpipark5_init(nx: i32, ny: i32) -> Result<(i32, i32, i32), Error> {
    let mut rank = 0i32;
    let mut i0 = 0i32;
    let mut nx_local = 0i32;
    let mut ierr = 0i32;
    unsafe { nfor_mpipark5_init(nx, ny, &mut rank, &mut i0, &mut nx_local, &mut ierr) };
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    Ok((rank, i0, nx_local))
}

/// run this rank's slab through the five-species carrier and return the
/// ghost-complete primitive state plus the measured seam-face disagreement
/// (bitwise zero when the halo places the same global columns on both
/// sides of every seam).
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn mpipark5_carrier(
    nx_l: usize,
    ny: usize,
    rho: &[f64],
    mx: &[f64],
    my: &[f64],
    e: &[f64],
    y: &[f64],
    bc_w: i32,
    bc_e: i32,
    bc_vals: &[f64],
    y_fill: &[f64],
) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, f64), Error> {
    let nn = nx_l * ny;
    if rho.len() != nn || mx.len() != nn || my.len() != nn || e.len() != nn || y.len() != 5 * nn {
        return Err(Error::InvalidArgs);
    }
    let nw = nx_l + 4;
    let mut rg = vec![0.0f64; nw * ny];
    let mut ug = vec![0.0f64; nw * ny];
    let mut vg = vec![0.0f64; nw * ny];
    let mut eg = vec![0.0f64; nw * ny];
    let mut yg = vec![0.0f64; 5 * nw * ny];
    let mut max_diff = 0.0f64;
    let mut ierr = 0i32;
    unsafe {
        nfor_mpipark5_carrier(
            nx_l as i32,
            ny as i32,
            rho.as_ptr(),
            mx.as_ptr(),
            my.as_ptr(),
            e.as_ptr(),
            y.as_ptr(),
            bc_w,
            bc_e,
            bc_vals.as_ptr(),
            y_fill.as_ptr(),
            rg.as_mut_ptr(),
            ug.as_mut_ptr(),
            vg.as_mut_ptr(),
            eg.as_mut_ptr(),
            yg.as_mut_ptr(),
            &mut max_diff,
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    Ok((rg, ug, vg, eg, yg, max_diff))
}

/// gather the padded local composition strip to rank 0. returns the
/// assembled global planes only on rank 0.
pub fn mpipark5_gather(nx: usize, ny: usize, yg: &[f64]) -> Result<Option<Vec<f64>>, Error> {
    // the decomposition is already up from the carrier call; re-initialising
    // it here would reset one rank's slab state out from under its peers.
    let rank = mpipark5_rank()?;
    let mut out = vec![0.0f64; 5 * nx * ny];
    let mut ierr = 0i32;
    unsafe {
        nfor_mpipark5_gather(
            nx as i32,
            ny as i32,
            yg.as_ptr(),
            out.as_mut_ptr(),
            &mut ierr,
        )
    };
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    if rank == 0 {
        Ok(Some(out))
    } else {
        Ok(None)
    }
}

/// this rank's zero-based slot in the mpipark5 decomposition.
pub fn mpipark5_rank() -> Result<i32, Error> {
    let mut rank = 0i32;
    let mut ierr = 0i32;
    unsafe { nfor_mpipark5_rank(&mut rank, &mut ierr) };
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    Ok(rank)
}
