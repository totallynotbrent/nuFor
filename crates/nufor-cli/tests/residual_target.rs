//! the 2d lanes honour `time.residual_target`.
//!
//! the case schema accepts `time.residual_target` and the format docs
//! promise an early stop when the residual drops below it, but the 2d
//! solver only ever stopped on `final_time` and `max_steps`. the 1d
//! solver had honoured the target since it shipped. a case that set
//! the target ran to its step cap and then said nothing about the
//! convergence it never checked.
//!
//! these gates drive the built binary end to end on a case whose field
//! settles: the target has to stop the march early, the run has to
//! report that it converged, and a target the field never reaches has
//! to leave the march running to the step cap.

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
    let d = std::env::temp_dir().join(format!("nufor_residual_{tag}_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// write a 2d case with a residual target.
///
/// the case is a blast in a closed box: the over-pressured fireball
/// diffuses away under the scheme's own numerical viscosity, so the
/// residual falls as the march runs and a target above the floor is
/// reachable. the case sets no stop time, so the residual target is
/// the only criterion that can end the run, which is the case the
/// schema accepts and the 2d lane used to ignore.
fn write_case(dir: &Path, name: &str, target: &str, max_steps: u32) -> PathBuf {
    let case = dir.join(format!("{name}.toml"));
    std::fs::write(
        &case,
        format!(
            r#"schema_version = 1

[metadata]
name = "{name}"
description = "a 2d case with a residual target"
case_revision = 1

[physics]
equations = "euler_2d"
gamma = 1.4
gas_constant = 287.0

[mesh]
nx = 24
ny = 16
x0 = -1.0
x1 = 1.0
y0 = -1.0
y1 = 1.0
source = "uniform"

[initial_condition]
type = "blast"
radius = 0.25
ambient = {{ rho = 1.0, u = 0.0, p = 1.0 }}
fireball = {{ rho = 1.0, u = 0.0, p = 10.0 }}

[boundaries]
left = "wall"
right = "wall"
bottom = "wall"
top = "wall"

[numerics]
flux = "hllc"
reconstruction = "muscl"
cfl = 0.4

[time]
final_time = 0.0
max_steps = {max_steps}
residual_target = {target}

[output]
interval_steps = 100000
formats = ["vtk"]
fields = ["rho", "p"]
"#
        ),
    )
    .unwrap();
    case
}

/// the step count the run reported.
fn reported_steps(out: &Output) -> usize {
    let text = stdout(out);
    text.lines()
        .find_map(|line| line.strip_prefix("steps: "))
        .and_then(|v| v.trim().parse::<usize>().ok())
        .unwrap_or_else(|| panic!("no step count in the run output:\n{text}"))
}

/// the 2d lane stops early once the residual falls under the target.
#[test]
fn two_d_residual_target_stops_the_march_early() {
    let d = tmpdir("stop");
    // a target the settling field reaches well before the step cap:
    // the closed box's residual falls through 5e-3 at about step 1950.
    let case = write_case(&d, "settled", "5e-3", 5000);
    let out = run(&["run", case.to_str().unwrap()], &d);
    assert!(
        out.status.success(),
        "the run failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = stdout(&out);
    assert!(
        text.contains("converged: true"),
        "the run did not report that it met the residual target:\n{text}"
    );
    let steps = reported_steps(&out);
    assert!(
        steps < 5000,
        "the march ran to its step cap ({steps} steps) instead of stopping on the residual target"
    );
    std::fs::remove_dir_all(&d).unwrap();
}

/// a target the field never reaches leaves the march on the step cap.
#[test]
fn an_unreachable_residual_target_leaves_the_march_running() {
    let d = tmpdir("unreachable");
    // a target below the residual floor: the march cannot stop on it.
    let case = write_case(&d, "unsettled", "1e-12", 120);
    let out = run(&["run", case.to_str().unwrap()], &d);
    assert!(
        out.status.success(),
        "the run failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = stdout(&out);
    assert!(
        text.contains("converged: false"),
        "the run claimed convergence against an unreachable target:\n{text}"
    );
    assert_eq!(
        reported_steps(&out),
        120,
        "the march did not run to its step cap"
    );
    std::fs::remove_dir_all(&d).unwrap();
}

/// a case that sets no stop time still runs: the target and the step
/// cap are the criteria, and the schema accepts that on its own.
#[test]
fn a_case_without_a_stop_time_runs_on_its_residual_target() {
    let d = tmpdir("no_stop_time");
    let case = write_case(&d, "nostop", "5e-3", 5000);
    let out = run(&["run", case.to_str().unwrap()], &d);
    assert!(
        out.status.success(),
        "the run failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(
        reported_steps(&out) > 0,
        "the march took no steps at all with a residual target set"
    );
    std::fs::remove_dir_all(&d).unwrap();
}
