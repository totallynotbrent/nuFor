//! smoke tests that drive the built `nufor` binary end to end.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_nufor")
}

/// the openmpi runtime directory, when the loader cannot find it on its
/// own. distro packaging splits the mpicc runtime out of the default
/// search path, so the binary fails to start without this.
fn mpi_lib_dir() -> Option<&'static str> {
    for dir in [
        "/usr/lib64/openmpi/lib",
        "/usr/lib/x86_64-linux-gnu/openmpi/lib",
        "/usr/lib/openmpi/lib",
    ] {
        if Path::new(dir).join("libmpi_mpifh.so.40").exists()
            || Path::new(dir).join("libmpi_mpifh.so").exists()
        {
            return Some(dir);
        }
    }
    None
}

fn run(args: &[&str], cwd: &PathBuf) -> Output {
    let mut cmd = Command::new(bin());
    cmd.current_dir(cwd).args(args);
    if let Some(dir) = mpi_lib_dir() {
        let existing = std::env::var("LD_LIBRARY_PATH").unwrap_or_default();
        let joined = if existing.is_empty() {
            dir.to_string()
        } else {
            format!("{dir}:{existing}")
        };
        cmd.env("LD_LIBRARY_PATH", joined);
    }
    cmd.output().unwrap()
}

fn stdout(o: &Output) -> String {
    String::from_utf8_lossy(&o.stdout).into_owned()
}

fn tmpdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nufor_cli_{tag}_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn version_prints_a_version() {
    let d = tmpdir("v");
    let o = run(&["version"], &d);
    assert!(stdout(&o).contains("nufor"));
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn mesh_reports_the_grid() {
    let d = tmpdir("m");
    let o = run(&["mesh", "8", "0", "8"], &d);
    assert!(stdout(&o).contains("cells: 8"));
    assert!(stdout(&o).contains("dx: 1"));
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn run_writes_a_restart_and_inspect_reads_it() {
    let d = tmpdir("r");
    let rst: PathBuf = d.join("run.rst");
    let run_out = run(&["run", "100", "0.2", "sod"], &d);
    assert!(
        run_out.stderr.is_empty(),
        "run stderr: {}",
        String::from_utf8_lossy(&run_out.stderr)
    );
    // the run above writes no restart unless the path is given; run again with it.
    let run2 = run(&["run", "100", "0.2", "sod", rst.to_str().unwrap()], &d);
    assert!(run2.status.success());
    let o = run(&["inspect", rst.to_str().unwrap()], &d);
    assert!(stdout(&o).contains("cells: 100"));
    std::fs::remove_dir_all(&d).unwrap();
}

/// a march that goes non-finite must report the divergence, not panic.
/// the run-log peak search used to unwrap a partial_cmp over a NaN
/// pressure, so a diverged case aborted the binary with exit 101.
#[test]
fn diverged_march_reports_instead_of_panicking() {
    let d = tmpdir("div");
    let case = d.join("diverged.toml");
    std::fs::write(
        &case,
        r#"schema_version = 1

[metadata]
name = "diverged"
description = "non-finite pressure"
case_revision = 1

[physics]
equations = "euler_2d"
gamma = 1.4
gas_constant = 287.0
mu = 1.716e-5
pr = 0.72

[mesh]
nx = 40
ny = 20
x0 = -1.0
x1 = 1.0
y0 = -1.0
y1 = 1.0
source = "uniform"

[initial_condition]
type = "uniform"
rho = 1.225
u = 85.75
p = nan

[boundaries]
left = "inflow"
right = "outflow"
bottom = "slip_wall"
top = "slip_wall"

[boundaries.inflow_state]
rho = 1.225
u = 85.75
p = nan

[numerics]
flux = "hllc"
reconstruction = "muscl"
cfl = 0.4

[time]
final_time = 0.01
max_steps = 20

[output]
interval_steps = 10
formats = ["vtk"]
fields = ["rho", "u", "p", "t", "mach"]
"#,
    )
    .unwrap();
    let o = run(&["run", case.to_str().unwrap()], &d);
    let stderr = String::from_utf8_lossy(&o.stderr).into_owned();
    assert!(
        !stderr.contains("panicked"),
        "the diverged march panicked instead of reporting: {stderr}"
    );
    assert!(
        stderr.contains("diverged"),
        "the divergence was not reported: {stderr}"
    );
    std::fs::remove_dir_all(&d).unwrap();
}
