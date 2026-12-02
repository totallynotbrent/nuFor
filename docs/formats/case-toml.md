---
title: case.toml
---

The case file is the reproducibility root of a nuFor run. A case
directory holds `case.toml` plus, once a solver exists, `mesh/`, `results/`,
`logs/`, and `research/`. Every number that defines a run lives in this one
file, so a case can be archived, diffed, and re-run from scratch.

The schema is versioned: `schema_version` must equal the version the binary
understands (currently `1`). A case with a newer schema version is rejected
instead of being mis-parsed. Validation is implemented in
`crates/nufor-config` (Rust), which also exercises the example below as its
canonical test fixture.

## Full example

The tutorial case, `cases/tutorial/case.toml` (Sod shock tube):

```toml
schema_version = 1

[metadata]
name = "sod-shock-tube"
description = "Classic Sod shock tube on a coarse tutorial mesh"
case_revision = 1

[physics]
equations = "euler_1d"
gamma = 1.4
gas_constant = 287.0
unit_system = "si"
reference = { rho = 1.0, p = 1.0, u = 0.0, l = 1.0 }

[mesh]
nx = 100
x0 = 0.0
x1 = 1.0
source = "uniform"

[initial_condition]
type = "two_state"
left = { rho = 1.0, u = 0.0, p = 1.0 }
right = { rho = 0.125, u = 0.0, p = 0.1 }

[boundaries]
left = "wall"
right = "wall"

[numerics]
flux = "hll"
reconstruction = "first_order"
cfl = 0.5

[time]
final_time = 0.2
max_steps = 10000
residual_target = 1.0e-10

[output]
interval_steps = 100
formats = ["csv", "vtk"]
fields = ["rho", "u", "p"]
```

## Field reference

Unlisted keys are rejected: a misspelled setting must fail loudly, never
silently change a run.

| Key | Type | Required | Constraint | Meaning |
|-----|------|----------|------------|---------|
| `schema_version` | int | yes | = 1 | Schema version gate. |
| `metadata.name` | string | yes | non-empty | Case name, used in logs and results. |
| `metadata.description` | string | no | | Free text: goal, expected result. |
| `metadata.case_revision` | int | no (default 1) | >= 1 | Revision counter for the case definition. |
| `physics.equations` | string | yes | `euler_1d` \| `euler_2d` \| `euler_3d` \| `euler_axi` \| `rans_2d_sa` | Equation set; the case-run wiring (`nufor run`) chooses the solver by this. `euler_axi` is axisymmetric Euler (see [[formats/case-body|the body section]]), `rans_2d_sa` the 2D Reynolds-averaged Navier-Stokes with Spalart-Allmaras. |
| `physics.gamma` | float | yes | > 1 | Ratio of specific heats; with `eos = "eqair"` this is the fallback for degenerate cells only. |
| `physics.eos` | string | no (default `perfect`) | `perfect` \| `eqair` \| `park2t` \| `park5` | Thermodynamic closure: constant-gamma perfect gas, equilibrium air via the CEA grid (see [[numerics/foundations/equilibrium-air|equilibrium air]]), two-temperature nitrogen with a live vibrational field (see [[numerics/foundations/two-temperature|two-temperature]]), or five-species finite-rate chemistry (see [[numerics/foundations/five-species|five species]]). |
| `physics.gas` | string | no (default `air`) | `air` \| `n2` | Freestream composition for `eos = "park5"`: standard air (0.767 N2 / 0.233 O2 by mass) or pure nitrogen for the dissociation gates. |
| `physics.gas_constant` | float | yes | > 0 | Specific gas constant, J/(kg K) in SI. |
| `physics.mechanism` | string | no (default `li2004-h2`) | `li2004-h2` \| `gri30` | Chemistry mechanism for the reacting lane: the nine-species hydrogen mechanism or the 53-species methane mechanism. `gri30` needs `eos = "combustion"`. The lane fixes the width of the composition the march carries and writes (see [[numerics/2d/gri30-chemistry|GRI-Mech chemistry]]). |
| `physics.unit_system` | string | no (default `si`) | `si` \| `nondim` | Unit convention for reported fields. |
| `physics.reference` | table | no | rho, p, l > 0 | Nondimensionalization reference state. |
| `physics.mu` | float | no | > 0 | Molecular dynamic viscosity; required for `rans_2d_sa`. For planar 2D euler cases, any positive value routes the run to the viscous march (see [[numerics/foundations/equilibrium-air#a-way-to-run-viscous|viscous closure]]). |
| `physics.wall_temperature` | float | no (default 0) | >= 0 | Wall temperature in K for viscous 2D runs; 0 (or absent) means an adiabatic wall, any positive value a fixed-temperature (cold) wall. |
| `physics.wall_emissivity` | float | no (default 0) | 0 <= epsilon <= 1 | Grey-body emissivity of the wall, for radiative heat exchange with the gas. One is a black wall. At engine temperatures radiation dominates the wall's heat load, so a wall drawn with conduction alone is not representative of a real chamber (see [[numerics/2d/engine-wall-bracket|engine wall bracket]]). Zero leaves the radiative term out. |
| `physics.wall_film_coefficient` | float | no (default 0) | >= 0 | Film heat-transfer coefficient in W/(m² K), the actively cooled regime: the coolant flowing through the wall's channels takes energy from the gas at a rate set by this coefficient and the gas-to-wall temperature difference. Omitting it leaves the film out and the wall radiates only. |
| `physics.pr` | float | no (default 0.72) | > 0 | Molecular Prandtl number for the heat flux. |
| `physics.turbulence.nu_tilde_inf` | float | required with `rans_2d_sa` | > 0 | Freestream SA working variable; the usual convention is three times the molecular kinematic viscosity. |
| `physics.turbulence.pr_t` | float | no (default 0.9) | > 0 | Turbulent Prandtl number for the eddy heat flux. |
| `mesh.nx` | int | yes | >= 2 | Number of cells (x for 2D/3D). |
| `mesh.x0` | float | yes | | Left domain edge. |
| `mesh.x1` | float | yes | > x0 | Right domain edge. |
| `mesh.ny` | int | no | >= 1 | Cells in y (required for euler_2d/3d; defaults to `nx`). |
| `mesh.y0` | float | no | | Lower y edge (defaults to `x0`). |
| `mesh.y1` | float | no | > y0 | Upper y edge (defaults to `x1`). |
| `mesh.nz` | int | no | >= 1 | Cells in z (required for euler_3d; defaults to `nx`). |
| `mesh.z0` | float | no | | Lower z edge (defaults to `x0`). |
| `mesh.z1` | float | no | > z0 | Upper z edge (defaults to `x1`). |
| `mesh.source` | string | no (default `uniform`) | `uniform` \| `file` \| `clustered` | `uniform` builds a grid from nx/x0/x1; `file` loads a structured mesh from `mesh.path`; `clustered` stretches the y axis toward a wall (see `first_cell`/`growth`/`cluster`). |
| `mesh.path` | string | no | | Mesh file read when `source = "file"`. |
| `mesh.format` | string | no | `vtk` \| `coordinates` | Mesh-file dialect when `source = "file"`; auto-detected when absent. `vtk` reads an ascii `RECTILINEAR_GRID` or `STRUCTURED_POINTS` block; `coordinates` reads per-axis face lists (one coordinate per line, `#`/blank between axes). |
| `mesh.first_cell` | float | yes when clustered | > 0 | First-cell height at the refined side when `source = "clustered"`. |
| `mesh.growth` | float | no (default `1.15`) | > 1 | Geometric growth ratio of successive cells on a clustered axis. |
| `mesh.cluster` | string | no (default `wall`) | `wall` \| `channel` \| `top` | Which side a clustered mesh refines: the bottom wall, both walls symmetric (needs an even `ny`), or the top wall. |
| `initial_condition.type` | string | yes | `uniform` \| `two_state` \| `blast` | IC shape. |
| `initial_condition` (uniform) | rho, u, p | yes | rho, p > 0 | Constant state. `t` is optional and gives the state its temperature in kelvin; the reacting lane reads it, and a premix left at the temperature its own gas constant implies sits below the chain's ignition floor. |
| `initial_condition` (two_state) | left, right | yes | rho, p > 0 per side | Left/right constant states, e.g. a shock tube (1D). Each side takes an optional `t`. |
| `initial_condition` (blast) | radius, ambient, fireball | yes | radius > 0; rho, p > 0 | Over-pressured fireball in ambient surroundings; the natural 2D/3D shock-tube. |
| `boundaries.left` | string | yes | `wall` \| `inflow` \| `outflow` \| `periodic` \| `profile_inflow` \| `slip_wall` \| `supersonic_inflow` \| `supersonic_outflow` \| `subsonic_outflow` \| `reservoir_inflow` | Left boundary condition. `profile_inflow` needs `[boundaries.inflow_profile]`; `supersonic_inflow` needs `[boundaries.inflow_state]`; `subsonic_outflow` needs `[boundaries.outflow_state]` for its back pressure; the full kind list lives in [[formats/case-body|the body section]]. |
| `boundaries.right` | string | yes | same set | Right boundary condition. |
| `boundaries.top` | string | no | same set | Top boundary, honored by the 2D solvers (default `outflow`). |
| `boundaries.bottom` | string | no | same set | Bottom boundary, honored by the 2D solvers (default `outflow`). A `wall` side is no-slip, which is what the SA model expects at a solid surface. |
| `boundaries.inflow_profile.type` | string | with a `profile_inflow` side | `blasius` \| `table` | How the inflow profile is prescribed. |
| `boundaries.inflow_profile.leading_edge` | float | with `type = "blasius"` | | The virtual x station where the layer starts, strictly upstream of the inflow face (the similarity solution is singular at the edge itself, so an edge at or past the inflow plane is rejected). |
| `boundaries.inflow_profile.path` | string | with `type = "table"` | | A profile file: one `y u v` row per line, y strictly increasing, `#` comments allowed. |
| `numerics.flux` | string | yes | `hll` \| `hllc` | Riemann solver / approximate flux. |
| `numerics.reconstruction` | string | yes | `first_order` \| `muscl` | Spatial reconstruction. Every lane honors it, including the cut-cell walls, which take the first-order update when the case asks for it. |
| `numerics.cfl` | float | yes | in (0, 1] | CFL number for the explicit time step. |
| `numerics.local_time_stepping` | bool | no (default false) | | Experimental steady-state acceleration, not time-accurate. The inviscid stage advances each cell at its own bound in residual form; the viscous stage holds the field at the minimum increment. Intermediate states are not conservative and on impulsive blunt-body starts the march can still fail, so the default global-dt path remains the validated one. |
| `time.final_time` | float | no (default 0) | >= 0 | Stop time. Zero means the case set no stop time. |
| `time.max_steps` | int | no (default 0) | >= 0 | Hard cap on iterations. |
| `time.residual_target` | float | no | > 0 | Early stop when the residual drops below this. The residual is the largest absolute change the step made to the conserved field. Every lane honours it: 1D, 2D, axisymmetric, curvilinear, 3D, and the MPI 2D path. |
| `time.restart_in` | string | no | | Seed the 2D run from this restart file instead of the initial condition; the file's mesh must match the case grid, and the run resumes at the file's time. |
| `time.restart_out` | string | no | | Write a restart file to this path when the run ends (serial and MPI paths). |
| `body` | table | no | | Optional immersed body; the shape set (`sphere_cone`, `sphere`, `polygon`) and keys live in [[formats/case-body|the body section]]. |
| `boundaries.inflow_state` | table | with a `supersonic_inflow` side | rho, p > 0 | The fixed state a supersonic inflow side carries (`v` optional, default 0; `t` optional, the inlet temperature in kelvin). |
| `boundaries.outflow_state` | table | with a `subsonic_outflow` side | p > 0 | The back pressure a subsonic outflow holds. Only the pressure field is read; a density or velocity in the table is ignored. |
| `output.interval_steps` | int | yes | >= 1 | Write cadence in solver steps. |
| `output.formats` | string list | yes | non-empty, `csv` \| `vtk` \| `hdf5` | Writers to run. |
| `output.fields` | string list | yes | non-empty | Fields written, e.g. `rho`, `u`, `p`. |

## Validation rules

Parse errors (bad TOML, unknown keys, wrong types) reject the file
immediately. After a successful parse the following value rules are checked,
and every violation is reported at once:

- name non-empty; case_revision >= 1
- gamma > 1; gas_constant > 0; reference rho/p/l > 0 when present
- mu > 0 and pr > 0 when present; for `rans_2d_sa`, mu and the
  `physics.turbulence` block are required with nu_tilde_inf > 0
- nx >= 2; x1 > x0
- every state has rho > 0 and p > 0
- CFL in (0, 1]
- final_time >= 0; residual_target > 0 when present
- at least one termination criterion: final_time > 0, max_steps > 0, or a
  residual_target
- interval_steps >= 1; formats and fields non-empty

A minimal `rans_2d_sa` case, a no-slip channel with the SA model:

```toml
schema_version = 1

[metadata]
name = "sa-channel"

[physics]
equations = "rans_2d_sa"
gamma = 1.4
gas_constant = 287.0
mu = 0.05

[physics.turbulence]
nu_tilde_inf = 0.15

[mesh]
nx = 64
ny = 64
x0 = 0.0
x1 = 1.0
y0 = 0.0
y1 = 1.0

[initial_condition]
type = "uniform"
rho = 1.0
u = 0.2
p = 1.0

[boundaries]
left = "outflow"
right = "outflow"
top = "wall"
bottom = "wall"

[numerics]
flux = "hllc"
reconstruction = "muscl"
cfl = 0.3

[time]
final_time = 1.0
max_steps = 100000

[output]
interval_steps = 500
formats = ["vtk"]
fields = ["rho", "u", "p"]
```

## Termination semantics

Three criteria can end a run, and a case may set any combination of them:

- `final_time` ends the run when the simulated time reaches it. The
  default of zero means the case set no stop time.
- `max_steps` ends the run when the step budget runs out.
- `residual_target` ends the run early, once the residual drops to or
  below it. The residual is the largest absolute change the step made to
  the conserved field, per field.

The stop time and the step cap are hard limits. The residual target is an
additional early stop: it never extends a run past `final_time`. A case
that sets only `max_steps` and `residual_target` runs until one of them
fires.

Every lane honours all three: 1D, 2D, axisymmetric, curvilinear, 3D, and
the MPI 2D path. A run that carries a residual target reports the final
residual and whether it met the target:

```
steps: 1948
time: 22.2791
final residual: 4.778e-03
converged: true
```

## What is not stored here

Solver identity (binary version and code revision) is stamped at run time into
result and log provenance, not hand-edited into the case file. HDF5 holds the
large numerical datasets; `case.toml` holds the interpretable description of
the run: units, reference state, mesh source, boundaries, initial condition,
termination criteria, and output fields all live here.

## Related

- [[architecture|Architecture]]

## See also

- [[numerics/foundations/output|Output]]
- [[numerics/foundations/restart|Restart]]
- [[numerics/foundations/diagnostics|Diagnostics]]
- [[operations/memory-budget|Memory budget]]
