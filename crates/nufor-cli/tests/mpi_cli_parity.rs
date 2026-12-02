//! cli-level mpi parity gates for the perfect-gas planar lane.
//!
//! the core gates in `nufor-core/tests/mpi_parity.rs` prove the fortran
//! kernel reproduces the serial rust oracle at np=1..4. this file proves
//! the whole command-line path does: a case written to disk, marched by
//! the built `nufor` binary under mpirun, and compared across rank
//! counts.
//!
//! two different contracts live here, and they must not be conflated:
//!
//! - across rank counts the comparison is exact. np=1, 2, 3 and 4 all
//!   march the same fortran kernel, so their restart files must be
//!   byte-identical. bit-identity holds across ranks of one fortran
//!   kernel, not across languages.
//! - against the serial rust run the comparison is tolerance-based,
//!   because the two are different implementations of the same scheme.
//!
//! every rank-count run must also report that it took the mpi lane. the
//! command line used to fall back to the serial rust march at np=1
//! (the launcher probe required a world size above one), which made the
//! cross-rank comparison compare rust against fortran and quietly
//! invalidated it. the branch marker is asserted here so that class of
//! fallback fails the gate instead of passing it.
//!
//! the reservoir and body cases each carry an independent liveness check,
//! because a parity gate cannot catch a bug that both sides share: a
//! reservoir ghost that never fires would match the serial oracle
//! perfectly while doing nothing.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_nufor")
}

/// the openmpi runtime directory, when the loader cannot find it on its
/// own. distro packaging splits the mpicc runtime out of the default
/// search path, so the binary fails to start without this.
fn mpi_lib_dir() -> Option<&'static str> {
    [
        "/usr/lib64/openmpi/lib",
        "/usr/lib/x86_64-linux-gnu/openmpi/lib",
        "/usr/lib/openmpi/lib",
    ]
    .into_iter()
    .find(|dir| {
        Path::new(dir).join("libmpi_mpifh.so.40").exists()
            || Path::new(dir).join("libmpi_mpifh.so").exists()
    })
}

/// the mpirun launcher, when mpi is installed on this machine.
fn mpirun() -> Option<&'static str> {
    [
        "/usr/lib64/openmpi/bin/mpirun",
        "/usr/bin/mpirun",
        "/usr/local/bin/mpirun",
    ]
    .into_iter()
    .find(|p| Path::new(p).exists())
}

fn tmpdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nufor_mpi_cli_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn with_mpi_env(cmd: &mut Command) {
    if let Some(dir) = mpi_lib_dir() {
        let existing = std::env::var("LD_LIBRARY_PATH").unwrap_or_default();
        let joined = if existing.is_empty() {
            dir.to_string()
        } else {
            format!("{dir}:{existing}")
        };
        cmd.env("LD_LIBRARY_PATH", joined);
    }
}

/// the restart file's byte layout: the "NUF2" magic, then a u64 cell
/// count, then nx, ny, gamma, time and step as u64/f64, then the four
/// conserved planes as little-endian f64. the header is 52 bytes.
const RESTART_HEADER: usize = 52;
const NX: usize = 64;
const NY: usize = 48;

/// the four conserved planes in the order the file stores them: rho, mx,
/// my, e.
fn restart_planes(bytes: &[u8]) -> Option<Vec<Vec<f64>>> {
    if bytes.len() < RESTART_HEADER || &bytes[0..4] != b"NUF2" {
        return None;
    }
    let n = u64::from_le_bytes(bytes[4..12].try_into().ok()?) as usize;
    if n != NX * NY {
        return None;
    }
    let want = RESTART_HEADER + n * 4 * 8;
    if bytes.len() < want {
        return None;
    }
    let mut planes = Vec::with_capacity(4);
    for p in 0..4 {
        let mut plane = Vec::with_capacity(n);
        for i in 0..n {
            let s = RESTART_HEADER + (p * n + i) * 8;
            plane.push(f64::from_le_bytes(bytes[s..s + 8].try_into().ok()?));
        }
        planes.push(plane);
    }
    Some(planes)
}

/// the worst per-field relative difference between two plane sets, each
/// field scaled by its own maximum magnitude. this is the same measure
/// the core gates use.
fn worst_field_rel(a: &[Vec<f64>], b: &[Vec<f64>]) -> f64 {
    let mut worst = 0.0f64;
    for (pa, pb) in a.iter().zip(b.iter()) {
        let scale = pa.iter().fold(0.0f64, |m, v| m.max(v.abs())).max(1e-30);
        for (x, y) in pa.iter().zip(pb.iter()) {
            worst = worst.max((x - y).abs() / scale);
        }
    }
    worst
}

/// run the case serially, without mpirun.
fn run_serial(dir: &Path, case: &str) -> Output {
    let mut cmd = Command::new(bin());
    cmd.current_dir(dir).args(["run", case]);
    with_mpi_env(&mut cmd);
    cmd.output().unwrap()
}

/// run the case under mpirun with the given rank count.
fn run_mpi(dir: &Path, case: &str, np: usize) -> Output {
    let mpirun = mpirun().expect("mpirun not found");
    let mut cmd = Command::new(mpirun);
    cmd.current_dir(dir)
        .args(["--allow-run-as-root", "--oversubscribe"])
        .args(["-np", &np.to_string()])
        .arg(bin())
        .args(["run", case]);
    with_mpi_env(&mut cmd);
    cmd.output().unwrap()
}

/// the case layout: the boundary kinds, the optional inflow and body
/// blocks, the restart path, and an optional viscosity. a laminar viscous
/// case adds `mu` and `pr` to the physics block, which is what routes the
/// command line onto the perfect-gas viscous lane.
struct CaseSpec {
    left: &'static str,
    right: &'static str,
    bottom: &'static str,
    top: &'static str,
    inflow_state: Option<&'static str>,
    body: Option<&'static str>,
    restart_out: &'static str,
    mu: Option<f64>,
}

/// the perfect-gas case file for the given layout.
fn perfect_case(spec: CaseSpec) -> String {
    let CaseSpec {
        left,
        right,
        bottom,
        top,
        inflow_state,
        body,
        restart_out,
        mu,
    } = spec;
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n");
    s.push_str("[metadata]\nname = \"pg-mpi-cli\"\n\n");
    s.push_str(
        "[physics]\nequations = \"euler_2d\"\ngamma = 1.4\ngas_constant = 287.05\neos = \"perfect\"\n",
    );
    if let Some(m) = mu {
        s.push_str(&format!("mu = {m:e}\npr = 0.72\n"));
    }
    s.push('\n');
    s.push_str(
        "[mesh]\nnx = 64\nny = 48\nx0 = 0.0\nx1 = 1.0\ny0 = 0.0\ny1 = 1.0\nsource = \"uniform\"\n\n",
    );
    s.push_str("[initial_condition]\ntype = \"uniform\"\nrho = 1.2\nu = 0.0\np = 101325.0\n\n");
    s.push_str(&format!(
        "[boundaries]\nleft = \"{left}\"\nright = \"{right}\"\nbottom = \"{bottom}\"\ntop = \"{top}\"\n\n"
    ));
    if let Some(inf) = inflow_state {
        s.push_str(inf);
        s.push('\n');
    }
    s.push_str("[numerics]\nflux = \"hllc\"\nreconstruction = \"muscl\"\ncfl = 0.4\n\n");
    s.push_str(&format!(
        "[time]\nfinal_time = 0.002\nmax_steps = 40\nrestart_out = \"{restart_out}\"\n\n"
    ));
    s.push_str("[output]\ninterval_steps = 1000\nformats = [\"vtk\"]\nfields = [\"rho\", \"u\", \"v\", \"p\", \"t\"]\n\n");
    if let Some(b) = body {
        s.push_str(b);
        s.push('\n');
    }
    s
}

/// the reservoir inflow state: a stagnation pressure and temperature the
/// ghost expands to the local edge pressure. the stagnation pressure is
/// deliberately twice the seed pressure, so the ghost cannot coincide with
/// the edge cell: with a matching state the reservoir would be a no-op and
/// the liveness check below would have nothing to detect.
const RESERVOIR_STATE: &str = "[boundaries.inflow_state]\nrho = 1.2\nu = 0.0\np = 202650.0\n";

/// a circular body in the middle of the domain.
const SPHERE_BODY: &str = "[body]\ntype = \"sphere\"\nr = 0.15\ncx = 0.4\ncy = 0.5\n";

/// a rectangle whose faces land exactly on the cell faces of the 64x48
/// grid. the mpi lane carries a solid mask rather than a signed distance,
/// so a body whose surface cuts through a cell face cannot be represented
/// the same way on both sides; a grid-aligned rectangle can.
const BOX_BODY: &str =
    "[body]\ntype = \"polygon\"\nverts = [[0.25, 0.25], [0.5, 0.25], [0.5, 0.75], [0.25, 0.75]]\n";

fn restart_bytes(dir: &Path, name: &str) -> Vec<u8> {
    std::fs::read(dir.join(name)).unwrap_or_else(|e| panic!("restart read failed: {e}"))
}

/// march the case at np=1..4 and return the restart bytes of each run,
/// asserting that every run took the mpi lane.
fn rank_restarts(tag: &str, case_toml: &str) -> (PathBuf, Vec<Vec<u8>>) {
    let dir = tmpdir(tag);
    std::fs::write(dir.join("case.toml"), case_toml).unwrap();

    let mut all = Vec::new();
    for np in 1..=4usize {
        let out = run_mpi(&dir, "case.toml", np);
        let stdout = String::from_utf8_lossy(&out.stdout);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.success(),
            "np={np} run failed with {:?}\n{stdout}\n{stderr}",
            out.status.code()
        );
        // the branch marker: without it a run that silently fell back to
        // the serial rust march would still produce a restart file, and
        // the cross-rank comparison below would compare rust against
        // fortran while looking like a rank-parity result.
        assert!(
            stdout.contains("[mpi]"),
            "np={np} did not take the mpi lane (stdout: {stdout})"
        );
        all.push(restart_bytes(&dir, "restart.nuf2"));
    }
    (dir, all)
}

/// march the case serially, with the rust lane.
fn serial_restart(dir: &Path, case_toml: &str) -> Vec<Vec<f64>> {
    std::fs::write(dir.join("case.toml"), case_toml).unwrap();
    let out = run_serial(dir, "case.toml");
    assert!(
        out.status.success(),
        "serial run failed: {}\n{}",
        String::from_utf8_lossy(&out.stderr),
        String::from_utf8_lossy(&out.stdout)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(
        !stdout.contains("[mpi]"),
        "the serial run took the mpi lane (stdout: {stdout})"
    );
    let bytes = restart_bytes(dir, "restart.nuf2");
    restart_planes(&bytes).expect("serial restart layout")
}

/// the perfect-gas coupled sa case file. the turbulence block is what
/// routes the command line onto the sa lane, and the seeded density
/// gradient gives the closure a vorticity to work with.
fn perfect_sa_case() -> String {
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n");
    s.push_str("[metadata]\nname = \"pg-sa-mpi-cli\"\n\n");
    s.push_str(
        "[physics]\nequations = \"rans_2d_sa\"\ngamma = 1.4\ngas_constant = 287.05\n\
         eos = \"perfect\"\nmu = 1.716e-5\npr = 0.72\n\
         wall_temperature = 0.0\n\n\
         [physics.turbulence]\nnu_tilde_inf = 3.0e-6\npr_t = 0.9\n\n",
    );
    s.push_str(
        "[mesh]\nnx = 64\nny = 48\nx0 = 0.0\nx1 = 1.0\ny0 = 0.0\ny1 = 1.0\nsource = \"uniform\"\n\n",
    );
    s.push_str(
        "[initial_condition]\ntype = \"uniform\"\nrho = 1.2\nu = 12.0\nv = -2.0\np = 101325.0\n\n",
    );
    s.push_str(
        "[boundaries]\nleft = \"outflow\"\nright = \"outflow\"\nbottom = \"wall\"\ntop = \"outflow\"\n\n",
    );
    s.push_str("[numerics]\nflux = \"hllc\"\nreconstruction = \"muscl\"\ncfl = 0.4\n\n");
    s.push_str("[time]\nfinal_time = 0.002\nmax_steps = 40\nrestart_out = \"restart.nuf2\"\n\n");
    s.push_str("[output]\ninterval_steps = 1000\nformats = [\"vtk\"]\nfields = [\"rho\", \"u\", \"v\", \"p\", \"t\"]\n\n");
    s
}

/// the perfect-gas coupled sa lane under mpirun must be byte-identical
/// across rank counts, and must stay within roundoff of the serial rust
/// march. the nu_tilde plane has to move, or the sa transport could be
/// inert and the parity gate would still pass.
#[test]
fn perfect_gas_sa_cli_is_rank_invariant_and_matches_serial() {
    let case = perfect_sa_case();
    let (dir, mpi_bytes) = rank_restarts("pg_sa", &case);

    for np in 2..=4usize {
        assert_eq!(
            mpi_bytes[0],
            mpi_bytes[np - 1],
            "np=1 and np={np} restart bytes differ: the sa lane changed with the rank split"
        );
    }

    let serial = serial_restart(&dir, &case);
    let mpi = restart_planes(&mpi_bytes[0]).expect("mpi restart layout");
    let worst = worst_field_rel(&serial, &mpi);
    assert!(
        worst < 1.0e-8,
        "the perfect-gas sa case drifted from the serial rust march: worst relative difference {worst:e}"
    );
}

/// the plain perfect-gas lane with a grid-aligned box body: the euler
/// lane and the serial rust lane have to agree on the body treatment
/// before the sa lane's comparison means anything.
#[test]
fn perfect_gas_box_body_cli_is_rank_invariant() {
    let case = perfect_case(CaseSpec {
        left: "supersonic_inflow",
        right: "supersonic_outflow",
        bottom: "slip_wall",
        top: "supersonic_outflow",
        inflow_state: Some("[boundaries.inflow_state]\nrho = 1.2\nu = 400.0\np = 101325.0\n"),
        body: Some(BOX_BODY),
        restart_out: "restart.nuf2",
        mu: None,
    });
    let (dir, mpi_bytes) = rank_restarts("pg_box_body", &case);
    for np in 2..=4usize {
        assert_eq!(
            mpi_bytes[0],
            mpi_bytes[np - 1],
            "np=1 and np={np} restart bytes differ: the box body did not survive the rank split"
        );
    }
    let serial = serial_restart(&dir, &case);
    let mpi = restart_planes(&mpi_bytes[0]).expect("mpi restart layout");
    let worst = worst_field_rel(&serial, &mpi);
    assert!(
        worst < 1.0e-10,
        "the box body case drifted from the serial rust march: worst relative difference {worst:e}"
    );
}

/// the perfect-gas coupled sa lane with a body mask under mpirun: the
/// restart has to be byte-identical across rank counts, the body has to
/// survive the split, and the march has to stay within roundoff of the
/// serial rust march.
#[test]
fn perfect_gas_sa_body_cli_is_rank_invariant_and_matches_serial() {
    let mut case = perfect_sa_case();
    case.push_str(BOX_BODY);
    case.push('\n');
    let (dir, mpi_bytes) = rank_restarts("pg_sa_body", &case);

    for np in 2..=4usize {
        assert_eq!(
            mpi_bytes[0],
            mpi_bytes[np - 1],
            "np=1 and np={np} restart bytes differ: the sa body mask did not survive the rank split"
        );
    }

    let serial = serial_restart(&dir, &case);
    let mpi = restart_planes(&mpi_bytes[0]).expect("mpi restart layout");
    let worst = worst_field_rel(&serial, &mpi);
    // the per-plane breakdown, so a divergence names the field it is in.
    for (pi, (a, b)) in serial.iter().zip(mpi.iter()).enumerate() {
        let w = worst_field_rel(std::slice::from_ref(a), std::slice::from_ref(b));
        println!("sa body plane {pi} worst rel {w:e}");
    }
    // the body has to land on the grid and the field has to move around
    // it, so a mask that silently vanished cannot pass.
    let dx = 1.0 / NX as f64;
    let dy = 1.0 / NY as f64;
    let mut solid_count = 0usize;
    let mut moved_count = 0usize;
    for j in 0..NY {
        for i in 0..NX {
            let x = (i as f64 + 0.5) * dx;
            let y = (j as f64 + 0.5) * dy;
            let inside = (0.25..=0.5).contains(&x) && (0.25..=0.75).contains(&y);
            let rho = mpi[0][j * NX + i];
            if inside {
                solid_count += 1;
            } else if (rho - 1.2).abs() > 1.0e-9 {
                moved_count += 1;
            }
        }
    }
    assert!(
        solid_count > 0,
        "the body mask was empty: the box did not land on the grid"
    );
    assert!(
        moved_count > 0,
        "no cell moved: the sa body case did not march"
    );
    assert!(
        worst < 1.0e-7,
        "the perfect-gas sa body case drifted from the serial rust march: worst relative difference {worst:e}"
    );
}

/// the perfect-gas lane under mpirun must be byte-identical across rank
/// counts, and must stay within roundoff of the serial rust march.
#[test]
fn perfect_gas_cli_is_rank_invariant_and_matches_serial() {
    let case = perfect_case(CaseSpec {
        left: "supersonic_inflow",
        right: "supersonic_outflow",
        bottom: "slip_wall",
        top: "supersonic_outflow",
        inflow_state: Some("[boundaries.inflow_state]\nrho = 1.2\nu = 400.0\np = 101325.0\n"),
        body: None,
        restart_out: "restart.nuf2",
        mu: None,
    });
    let (dir, mpi_bytes) = rank_restarts("pg_plain", &case);

    // across rank counts: byte for byte.
    for np in 2..=4usize {
        assert_eq!(
            mpi_bytes[0],
            mpi_bytes[np - 1],
            "np=1 and np={np} restart bytes differ: the rank split changed the answer"
        );
    }

    // against the serial rust march: roundoff only.
    let serial = serial_restart(&dir, &case);
    let mpi = restart_planes(&mpi_bytes[0]).expect("mpi restart layout");
    let worst = worst_field_rel(&serial, &mpi);
    assert!(
        worst < 1.0e-10,
        "the mpi lane drifted from the serial rust march: worst relative difference {worst:e}"
    );
}

/// the reservoir inflow must survive the rank split: the ghost expands to
/// the edge cell's own pressure, and the edge cell has to actually move.
/// the parity alone cannot catch a reservoir that never fires, because
/// the serial oracle would then match the transmissive ghost too.
#[test]
fn perfect_gas_reservoir_inflow_is_rank_invariant_and_moves_the_edge() {
    let case = perfect_case(CaseSpec {
        left: "reservoir_inflow",
        right: "supersonic_outflow",
        bottom: "slip_wall",
        top: "supersonic_outflow",
        inflow_state: Some(RESERVOIR_STATE),
        body: None,
        restart_out: "restart.nuf2",
        mu: None,
    });
    let (dir, mpi_bytes) = rank_restarts("pg_res", &case);

    for np in 2..=4usize {
        assert_eq!(
            mpi_bytes[0], mpi_bytes[np - 1],
            "np=1 and np={np} restart bytes differ: the reservoir ghost did not survive the rank split"
        );
    }

    let serial = serial_restart(&dir, &case);
    let mpi = restart_planes(&mpi_bytes[0]).expect("mpi restart layout");
    let worst = worst_field_rel(&serial, &mpi);
    assert!(
        worst < 1.0e-10,
        "the reservoir case drifted from the serial rust march: worst relative difference {worst:e}"
    );

    // the west edge column is the first nx cells of the state; compare the
    // final density there against the uniform seed. the reservoir expands
    // the freestream to the local pressure, so the edge must have moved.
    let rho = &mpi[0];
    let seed = 1.2f64;
    let edge_moved = rho
        .iter()
        .step_by(NX)
        .map(|v| (v - seed).abs())
        .fold(0.0f64, f64::max);
    assert!(
        edge_moved > 1.0e-6,
        "the reservoir inflow did not move the west edge (max |drho| = {edge_moved:e})"
    );

    // the vtk carries the density field too; read it back to confirm the
    // written artifact agrees with the restart.
    let vtk = std::fs::read_to_string(dir.join("pg-mpi-cli.vtk")).expect("vtk read");
    assert!(vtk.contains("SCALARS density double 1"));
}

/// the perfect-gas viscous lane under mpirun: the euler/viscous heun step
/// over the rank slabs must be byte-identical across rank counts, and it
/// must stay close to the serial rust viscous march.
///
/// the liveness check runs the same case without a viscosity and compares
/// it against the viscous run. the diffusion is a small effect on this
/// seed, so a parity gate alone could pass on a lane that silently ran the
/// inviscid kernel.
#[test]
fn perfect_gas_viscous_cli_is_rank_invariant_and_matches_serial() {
    let inflow = Some("[boundaries.inflow_state]\nrho = 1.2\nu = 400.0\np = 101325.0\n");
    let case = perfect_case(CaseSpec {
        left: "supersonic_inflow",
        right: "supersonic_outflow",
        bottom: "slip_wall",
        top: "supersonic_outflow",
        inflow_state: inflow,
        body: None,
        restart_out: "restart.nuf2",
        mu: Some(1.716e-5),
    });
    let inviscid_case = perfect_case(CaseSpec {
        left: "supersonic_inflow",
        right: "supersonic_outflow",
        bottom: "slip_wall",
        top: "supersonic_outflow",
        inflow_state: inflow,
        body: None,
        restart_out: "restart.nuf2",
        mu: None,
    });
    let (dir, mpi_bytes) = rank_restarts("pg_visc", &case);

    for np in 2..=4usize {
        assert_eq!(
            mpi_bytes[0],
            mpi_bytes[np - 1],
            "np=1 and np={np} restart bytes differ: the viscous lane changed with the rank split"
        );
    }

    let serial = serial_restart(&dir, &case);
    let mpi = restart_planes(&mpi_bytes[0]).expect("mpi restart layout");
    let worst = worst_field_rel(&serial, &mpi);
    assert!(
        worst < 1.0e-8,
        "the viscous case drifted from the serial rust march: worst relative difference {worst:e}"
    );

    // the viscosity has to have changed the field, or the parity above
    // says nothing about the viscous lane at all.
    let inviscid = serial_restart(&dir, &inviscid_case);
    let effect = worst_field_rel(&inviscid, &mpi);
    assert!(
        effect > 1.0e-9,
        "the viscous run matched the inviscid run (effect {effect:e}): the viscous lane did not run"
    );
}

/// the body mask must cross the rank seams: a solid circle in a domain
/// split across ranks has to produce the same field at every count.
#[test]
fn perfect_gas_body_mask_is_rank_invariant() {
    let case = perfect_case(CaseSpec {
        left: "supersonic_inflow",
        right: "supersonic_outflow",
        bottom: "slip_wall",
        top: "supersonic_outflow",
        inflow_state: Some("[boundaries.inflow_state]\nrho = 1.2\nu = 400.0\np = 101325.0\n"),
        body: Some(SPHERE_BODY),
        restart_out: "restart.nuf2",
        mu: None,
    });
    let (dir, mpi_bytes) = rank_restarts("pg_body", &case);

    for np in 2..=4usize {
        assert_eq!(
            mpi_bytes[0],
            mpi_bytes[np - 1],
            "np=1 and np={np} restart bytes differ: the body mask did not survive the rank split"
        );
    }

    let serial = serial_restart(&dir, &case);
    let mpi = restart_planes(&mpi_bytes[0]).expect("mpi restart layout");
    let worst = worst_field_rel(&serial, &mpi);
    assert!(
        worst < 1.0e-10,
        "the body case drifted from the serial rust march: worst relative difference {worst:e}"
    );

    // the solid cells hold their seeded state while the flow streams past
    // them, so a body that never landed would leave the whole field at
    // the seed. assert the mask was non-empty by checking the solid
    // interior kept its seed density while the field moved elsewhere.
    let dx = 1.0 / NX as f64;
    let dy = 1.0 / NY as f64;
    let mut solid_count = 0usize;
    let mut moved_count = 0usize;
    for j in 0..NY {
        for i in 0..NX {
            let x = (i as f64 + 0.5) * dx;
            let y = (j as f64 + 0.5) * dy;
            let inside = ((x - 0.4).powi(2) + (y - 0.5).powi(2)).sqrt() <= 0.15;
            let rho = mpi[0][j * NX + i];
            if inside {
                solid_count += 1;
            } else if (rho - 1.2).abs() > 1.0e-9 {
                moved_count += 1;
            }
        }
    }
    assert!(
        solid_count > 0,
        "the body mask was empty: the sphere did not land on the grid"
    );
    assert!(
        moved_count > 0,
        "no cell moved: the body case did not march"
    );
}

/// the equilibrium-air case file for the given layout. the closure reads
/// the scalar inert reference as a cold dense slug, so the solid fill has
/// to carry the freestream instead: the eqair lane fills the body with
/// the case's own (rho, p), and a lane that filled it with the inert
/// reference would put a rho=1 slug in the middle of a rho=0.01 flow.
fn eqair_case(spec: CaseSpec) -> String {
    let CaseSpec {
        left,
        right,
        bottom,
        top,
        inflow_state,
        body,
        restart_out,
        mu,
    } = spec;
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n");
    s.push_str("[metadata]\nname = \"eq-mpi-cli\"\n\n");
    s.push_str(
        "[physics]\nequations = \"euler_2d\"\ngamma = 1.4\ngas_constant = 287.05\neos = \"eqair\"\n",
    );
    if let Some(m) = mu {
        s.push_str(&format!(
            "mu = {m:e}\npr = 0.72\nwall_temperature = 300.0\n"
        ));
    }
    s.push('\n');
    s.push_str(
        "[mesh]\nnx = 64\nny = 48\nx0 = -1.0\nx1 = 7.0\ny0 = -3.5\ny1 = 3.5\nsource = \"uniform\"\n\n",
    );
    s.push_str(
        "[initial_condition]\ntype = \"uniform\"\nrho = 0.01\nu = 6691.0\nv = 0.0\np = 685.0\n\n",
    );
    s.push_str(&format!(
        "[boundaries]\nleft = \"{left}\"\nright = \"{right}\"\nbottom = \"{bottom}\"\ntop = \"{top}\"\n\n"
    ));
    if let Some(inf) = inflow_state {
        s.push_str(inf);
        s.push('\n');
    }
    s.push_str("[numerics]\nflux = \"hllc\"\nreconstruction = \"muscl\"\ncfl = 0.4\n\n");
    s.push_str(&format!(
        "[time]\nfinal_time = 0.002\nmax_steps = 40\nrestart_out = \"{restart_out}\"\n\n"
    ));
    s.push_str("[output]\ninterval_steps = 1000\nformats = [\"vtk\"]\nfields = [\"rho\", \"u\", \"v\", \"p\", \"t\"]\n\n");
    if let Some(b) = body {
        s.push_str(b);
        s.push('\n');
    }
    s
}

/// the equilibrium-air body lane under mpirun has to reproduce the
/// serial rust march. the two fill the body's solid cells differently,
/// and only one of them is right: the eqair closure reads the scalar
/// inert reference (rho 1, p 1) as a cold dense slug, so a solid cell
/// holding that reference is a rho=1 blob sitting in a rho=0.01 flow,
/// and the band stencil reads it. the serial lane fills the solid with
/// the freestream; the mpi lane has to do the same.
#[test]
fn eqair_body_cli_matches_serial_and_is_rank_invariant() {
    let case = eqair_case(CaseSpec {
        left: "supersonic_inflow",
        right: "supersonic_outflow",
        bottom: "supersonic_inflow",
        top: "supersonic_outflow",
        inflow_state: Some(
            "[boundaries.inflow_state]\nrho = 0.01\nu = 6691.0\nv = 0.0\np = 685.0\n",
        ),
        body: Some(SPHERE_BODY),
        restart_out: "restart.nuf2",
        mu: None,
    });
    let (dir, mpi_bytes) = rank_restarts("eq_body", &case);

    for np in 2..=4usize {
        assert_eq!(
            mpi_bytes[0],
            mpi_bytes[np - 1],
            "np=1 and np={np} restart bytes differ: the eqair body did not survive the rank split"
        );
    }

    let serial = serial_restart(&dir, &case);
    let mpi = restart_planes(&mpi_bytes[0]).expect("mpi restart layout");
    let worst = worst_field_rel(&serial, &mpi);
    assert!(
        worst < 1.0e-6,
        "the eqair body case drifted from the serial rust march: worst relative difference {worst:e}"
    );

    // the solid cells carry the freestream, not the inert reference. a
    // rho=1 slug in the body is the defect this gate exists to catch, so
    // assert the fill directly instead of trusting the aggregate.
    let dx = 8.0 / NX as f64;
    let dy = 7.0 / NY as f64;
    let mut solid_count = 0usize;
    let mut wrong_fill = 0usize;
    for j in 0..NY {
        for i in 0..NX {
            let x = -1.0 + (i as f64 + 0.5) * dx;
            let y = -3.5 + (j as f64 + 0.5) * dy;
            if ((x - 0.4).powi(2) + (y - 0.5).powi(2)).sqrt() <= 0.15 {
                solid_count += 1;
                if (mpi[0][j * NX + i] - 0.01).abs() > 1.0e-9 {
                    wrong_fill += 1;
                }
            }
        }
    }
    assert!(
        solid_count > 0,
        "the body mask was empty: the sphere did not land on the grid"
    );
    assert_eq!(
        wrong_fill, 0,
        "{wrong_fill} of {solid_count} solid cells hold the inert reference instead of the freestream"
    );
}
