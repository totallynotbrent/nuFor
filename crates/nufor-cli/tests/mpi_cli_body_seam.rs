//! cli-level mpi gate for a body that straddles a rank seam.
//!
//! the fortran viscous and sa kernels compute the body-adjacent gradient
//! override from the mask of the cell on the far side of a wall. a body
//! sitting on a rank seam puts that wall on the boundary between two
//! ranks, so the override has to read the neighbour's mask across the
//! seam and its stencil has to reach the neighbour's cells. the seam face
//! then averages the gradient of an owned cell with the gradient of a
//! ghost cell, so the override has to be applied at the ghost column too.
//!
//! the defect this gate catches: the override loop stopped at the owned
//! columns, so the ghost column kept its plain centred difference while
//! the owned column beside it got the one-sided wall stencil. the seam
//! face averaged the two and the answer depended on the rank split. the
//! measured drift was 5.87e-06 on the x-momentum after one step and
//! 7.44e-05 on the turbulence plane after three.
//!
//! the contract checked here is bit-identity across the rank counts of
//! one fortran kernel. the serial rust march is a different implementation
//! of the same scheme and is not part of this comparison.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_nufor")
}

/// the openmpi runtime directory, when the loader cannot find it on its
/// own. distro packaging splits the mpicc runtime out of the default
/// search path.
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
    let d = std::env::temp_dir().join(format!("nufor_mpi_seam_{tag}_{}", std::process::id()));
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

/// the restart layout: the "NUF2" magic, then a u64 cell count, nx, ny,
/// gamma, time and step, then the conserved planes as little-endian f64.
/// the header is 52 bytes and the sa lane appends a turbulence plane.
const RESTART_HEADER: usize = 52;
const NX: usize = 48;
const NY: usize = 32;

/// the density plane of a restart file.
fn density_plane(bytes: &[u8]) -> Option<Vec<f64>> {
    if bytes.len() < RESTART_HEADER || &bytes[0..4] != b"NUF2" {
        return None;
    }
    let n = u64::from_le_bytes(bytes[4..12].try_into().ok()?) as usize;
    if n != NX * NY {
        return None;
    }
    let mut plane = Vec::with_capacity(n);
    for i in 0..n {
        let s = RESTART_HEADER + i * 8;
        plane.push(f64::from_le_bytes(bytes[s..s + 8].try_into().ok()?));
    }
    Some(plane)
}

/// an eqair case with a sphere whose centre sits exactly on the rank
/// seam of a two-rank split. the mesh is 48 columns wide, so the seam
/// falls between column 23 and 24, and the sphere of radius 0.2 spans
/// about ten columns around it. its top and bottom extremities cross the
/// seam, which is where the body-adjacent gradient override and the
/// seam face meet.
fn eqair_body_case(sa: bool) -> String {
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n");
    s.push_str("[metadata]\nname = \"seam-body\"\n\n");
    if sa {
        s.push_str(
            "[physics]\nequations = \"rans_2d_sa\"\neos = \"eqair\"\ngamma = 1.4\n\
             gas_constant = 287.0\nmu = 1.716e-5\npr = 0.71\nwall_temperature = 0.0\n\n\
             [physics.turbulence]\nnu_tilde_inf = 3.0e-6\npr_t = 0.9\n\n",
        );
    } else {
        s.push_str(
            "[physics]\nequations = \"euler_2d\"\neos = \"eqair\"\ngamma = 1.4\n\
             gas_constant = 287.0\nmu = 1.716e-5\npr = 0.71\nwall_temperature = 0.0\n\n",
        );
    }
    s.push_str(
        "[mesh]\nnx = 48\nny = 32\nx0 = 0.0\nx1 = 1.0\ny0 = 0.0\ny1 = 0.6666666666666666\n\
         source = \"uniform\"\n\n",
    );
    s.push_str("[body]\ntype = \"sphere\"\nr = 0.2\ncx = 0.5\ncy = 0.3333333333333333\n\n");
    s.push_str(
        "[initial_condition]\ntype = \"uniform\"\nrho = 0.004\nu = 6960.0\nv = 287.0\np = 101325.0\n\n",
    );
    s.push_str(
        "[boundaries]\nleft = \"outflow\"\nright = \"outflow\"\ntop = \"outflow\"\n\
         bottom = \"slip_wall\"\n\n",
    );
    s.push_str(
        "[numerics]\nflux = \"hllc\"\nreconstruction = \"muscl\"\ncfl = 0.3\nthreads = 1\n\n",
    );
    s.push_str("[time]\nfinal_time = 0.0000035\nmax_steps = 3\nrestart_out = \"restart.nuf2\"\n\n");
    s.push_str("[output]\ninterval_steps = 100000\nformats = [\"vtk\"]\nfields = [\"rho\", \"u\", \"v\", \"p\"]\n");
    s
}

/// march the case at np=1..4 and return the restart bytes of each run.
fn rank_restarts(tag: &str, case_toml: &str) -> Vec<Vec<u8>> {
    let dir = tmpdir(tag);
    std::fs::write(dir.join("case.toml"), case_toml).unwrap();
    let launcher = mpirun().expect("mpirun not found");

    let mut all = Vec::new();
    for np in 1..=4usize {
        let mut cmd = Command::new(launcher);
        cmd.current_dir(&dir)
            .args(["--allow-run-as-root", "--oversubscribe"])
            .args(["-np", &np.to_string()])
            .arg(bin())
            .args(["run", "case.toml"]);
        with_mpi_env(&mut cmd);
        let out: Output = cmd.output().unwrap();
        let stdout = String::from_utf8_lossy(&out.stdout);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.success(),
            "np={np} run failed with {:?}\n{stdout}\n{stderr}",
            out.status.code()
        );
        // the branch marker: a run that fell back to the serial rust
        // march would still write a restart file, and the comparison
        // below would compare rust against fortran while looking like a
        // rank-parity result.
        assert!(
            stdout.contains("[mpi]"),
            "np={np} did not take the mpi lane (stdout: {stdout})"
        );
        all.push(std::fs::read(dir.join("restart.nuf2")).expect("restart read"));
    }
    // the restart bytes are in memory now, so the case directory can go.
    let _ = std::fs::remove_dir_all(&dir);
    all
}

/// compare two restart files and report the first place they differ.
/// a plain assert_eq on two byte vectors prints the whole file, which
/// buries the actual difference.
fn assert_same(a: &[u8], b: &[u8], np: usize) {
    if a == b {
        return;
    }
    let first = a
        .iter()
        .zip(b.iter())
        .position(|(x, y)| x != y)
        .unwrap_or(a.len().min(b.len()));
    let cell = first.saturating_sub(RESTART_HEADER) / 8;
    let plane = cell / (NX * NY);
    let names = ["rho", "mx", "my", "e", "aux"];
    let plane_name = names.get(plane).copied().unwrap_or("?");
    let within = cell % (NX * NY);
    let va = f64::from_le_bytes(a[first..first + 8].try_into().unwrap());
    let vb = f64::from_le_bytes(b[first..first + 8].try_into().unwrap());
    panic!(
        "np=1 and np={np} disagree: first differing byte at offset {first}, \
         plane {plane_name} cell i={} j={}, value {va:e} vs {vb:e}. the body \
         on the seam changed the answer with the rank split.",
        within % NX,
        within / NX,
    );
}

/// a body that straddles a rank seam must not change the answer when the
/// domain is split. the viscous lane's body-adjacent gradient override
/// reaches across the seam, so the seam face averages an owned cell's
/// gradient with a ghost cell's gradient and both have to be computed the
/// same way at every rank count.
#[test]
fn eqair_viscous_body_on_a_rank_seam_is_rank_invariant() {
    let case = eqair_body_case(false);
    let bytes = rank_restarts("visc_seam", &case);

    for np in 2..=4usize {
        assert_same(&bytes[0], &bytes[np - 1], np);
    }

    // liveness: the body case has to have marched, or a body that never
    // landed would pass the parity above trivially.
    let rho = density_plane(&bytes[0]).expect("restart layout");
    let seed = 0.004f64;
    let moved = rho.iter().filter(|v| (**v - seed).abs() > 1.0e-9).count();
    assert!(moved > 0, "no cell moved: the body case did not march");
}

/// the same seam for the sa lane. the sa step adds the turbulence
/// transport on top of the viscous add, so it exercises the same override
/// through a different kernel.
#[test]
fn eqair_sa_body_on_a_rank_seam_is_rank_invariant() {
    let case = eqair_body_case(true);
    let bytes = rank_restarts("sa_seam", &case);

    for np in 2..=4usize {
        assert_same(&bytes[0], &bytes[np - 1], np);
    }

    let rho = density_plane(&bytes[0]).expect("restart layout");
    let seed = 0.004f64;
    let moved = rho.iter().filter(|v| (**v - seed).abs() > 1.0e-9).count();
    assert!(moved > 0, "no cell moved: the body case did not march");
}
