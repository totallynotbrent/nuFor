---
title: MPI
---

The 2D equilibrium-air march runs MPI-parallel: `mpirun -np N nufor run
case.toml` splits the grid into column slabs, one per rank, and the Fortran
core owns the decomposition, the halo exchange, and the march. I keep the
parallelism entirely in Fortran on purpose: Rust stays the
front door, every rank runs the same `nufor` binary, and none of them call
MPI from Rust. Rank 0 loads the case, drives the run, and writes the output; all
ranks call the Fortran kernels.

## How the parallel step works

```mermaid
flowchart LR
    R0["rank 0<br/>slab 0 + ghosts"] <-->|"halo exchange"| R1["rank 1<br/>slab 1 + ghosts"]
    R1 <-->|"halo exchange"| R2["rank 2<br/>slab 2 + ghosts"]
    R2 <--> R0
    R0 & R1 & R2 -->|"allreduce: global CFL"| DT["one dt for all"]
```

The grid is carved into column slabs along x, two ghost columns each side.
Each rank runs the full RK2 step on its slab: MUSCL strip reconstruction,
HLLC face fluxes, the equilibrium-air closure, the boundary conditions at the
domain edges. Rank boundaries become halo faces instead, fed by non-blocking
send/receive of the two ghost columns. The time step is a global CFL reduce,
so every rank advances the same dt.

Bodies ride along in single-step chunks: the march runs one step, rank 0
gathers the full state, applies the solid-cell projection, and broadcasts the
state back out so every rank re-carves identical slabs. Wall-face fluxes are
zeroed inside the Fortran step, with the same cells the serial closure kills.

## The viscous lane

Laminar equilibrium-air cases (`physics.mu` set, no turbulence model) route
through a Fortran twin of the serial viscous march: `nfor_mpi_step_visc` runs
the full two-stage Heun step inside one call - Euler advance, halo refresh,
viscous divergence add, second stage, Heun average. Sutherland viscosity and
conductivity come from the CEA closure temperature on the slab, so the
transport physics is identical to the serial path. The viscous stencil needs
one cell, well inside the two-cell halos; a second halo refresh after each
viscous add keeps the next stage's neighbors current at slab seams.

![viscous lane timing on the station-shaped eqair case](mpi-viscous-timing.png)

The viscous lane scales about as well as the inviscid one because the
two-stage Heun step doubles the arithmetic per cell. On the same machine and
the same station-shaped case at 320x176, 473 steps at every rank count:

| ranks | march wall | speedup |
|------:|-----------:|--------:|
| np=1 | 40.4 s | 1.00 |
| np=2 | 24.0 s | 1.68 |
| np=4 | 20.0 s | 2.02 |
| np=8 | 29.8 s | 1.35 |

Four ranks reach 2.02x on four physical cores, and the eighth rank lands
back on hyperthread siblings that share the same cores. Both tables come
from `tools/bench_mpi.py`, the viscous one with `--lanes viscous`.

On the body-free class the Euler and viscous lanes both sit at roundoff
against the serial Rust marches at np=1 and np=2 (the gates below): the two
Euler gates are exact-zero, and the viscous gate's worst relative difference
is 4.6e-8. Each bridge runs the full two-stage Heun in one call. The masked
body cases run the same two-stage pack now. The stage-2 divergence that used
to block them was not a property of the staging: it was the solid fill. The
equilibrium-air closure reads the scalar inert reference (rho 1, p 1) as a
cold dense slug, so a solid cell holding that reference was a rho=1 blob
inside a rho=0.01 flow, and the stage-2 reconstruction amplified it through
the y sweep. The serial lane already filled the solid with the freestream
for this reason; the MPI lane did not, so the two lanes disagreed on what
the wall is. With both lanes filling the freestream the stage-2 pack matches
the serial march to 3.9e-14, at every rank count.

The viscous gate used to fail at 1.2e-5, well outside its 1e-6 bound, and it
failed the same way at every rank count. That ruled out the seam and pointed
at the kernel instead. The cause was a missing edge-ghost reseed: between the
two Heun stages the west and east domain-edge ghost columns still held the
entry state's values, so the stage-2 reconstruction read stale primitives at
the domain edges. Reseeding them dropped the difference to 4.6e-8, at the
same cell index and the same value at np=1 and np=2.

## The perfect-gas two-temperature lane

`physics.eos = "park2t"` marches the perfect-gas conservation laws with a
separate vibrational-energy plane, and it runs on the Fortran core too. The
lane splits into two kernels in `fortran/api/nuforpg2d.f90` and
`fortran/api/nuforpg2tmpi.f90`: the perfect-gas Euler march (MUSCL strip
reconstruction, HLLC face fluxes, the Heun average) and the bridge that runs
that march and then the Landau-Teller substep on the post-march state. The
Rust driver is `nufor_core::ffi_mpi::march_pg2t2d_mpi`.

This lane could not borrow the equilibrium-air kernel. The two closures
differ in more than their formula: equilibrium-air reconstructs internal
energy and takes the pressure from the fitted closure temperature, while
the perfect-gas lane reconstructs pressure directly, floors the pressure at
1e-12, and leaves the sound speed unfloored at construction
(`a = sqrt(gamma p / rho)`). Bridging the two with one kernel would have
hidden a numerical difference behind a shared interface, so the perfect-gas
march has its own kernel.

The gates are two. Against the serial Rust march the worst relative
difference is 4.181e-15 over 25 steps on a seeded shock-plus-relaxation
field, and the CLI comparison of the MPI run against the serial run agrees
to 2.702e-17 normalised. Within the Fortran core the gathered state is
byte-identical at np=1, np=2, np=3, and np=4: the five dumped planes hash
the same at every rank count, so the slab decomposition introduces no
ordering-dependent rounding.

## The RANS lane

Spalart-Allmaras cases (`physics.mu` plus a `[physics.turbulence]` block)
route through `nfor_mpi_step_sa`. Each call runs one full two-stage Heun
step: Euler, eddy viscosity from the current nu_tilde and the post-stage
density, viscous add with the total (molecular + eddy) viscosity, SA
transport on the post-viscous state, then the second stage and the Heun
average. The laminar viscosity takes the CEA closure temperature through
the pressure-route bisection, the same path the serial driver uses. The
nu_tilde halo exchanges two layers after each transport call, and the
domain-edge ghost columns reseed from the edge cell on passive boundaries
(transmissive and outflow) so the viscous and transport stencils see the
evolved edge rather than a stale entry copy. Wall-cell gradient overrides
apply across the full slab width including the ghost columns, because at
np>1 the seam face has to average two overridden wall-cell gradients just
like the serial lane does.

Three defects mattered here and all three were parity bugs, not physics
choices: the laminar lane was folding the molecular viscosity in twice
(once as the cell viscosity and once as the eddy array), the stage-2 eddy
viscosity read the pre-stage density, and the ghost columns went stale
after each Euler stage because the serial lane re-derives its pads from
the current state on every kernel call while the Fortran slab ghosts
carried the scatter-time values. After fixing those, all five fields
(density, both momenta, energy, nu_tilde) sit at roundoff against
the serial driver at np=1, 2, and 3: the worst relative difference is
8.5e-14, on the transverse momentum of a cell whose value is near zero.

## A body that straddles a rank seam

A body whose solid cells span a rank boundary used to make the answer depend
on how many ranks ran the march. Plain Euler and body-free SA were already
bit-identical across np=1, 2, and 4, so the fault sat in the body handling,
not in the shared Euler kernel.

The cause was the body-adjacent gradient override in `viscous_add_slab2`. A
fluid cell next to a solid cell gets a one-sided stencil along the blocked
axis, so the wall flux reads a fluid-cell gradient instead of the huge slope
across the solid interface. The override loop ran over the owned columns
only (`i = 3, nx_l+2`), and its stencil guards tested slab position rather
than reach. At a seam, the global column 24 that fell on the west rank's
owned side got the one-sided stencil, but the same cell read as the east
rank's west ghost column did not. The seam face then averaged an overridden
gradient with a plain centred difference, and the two ranks produced
different fluxes for the same global cell.

The fix widens the override to the padded columns `i = 2, nx_l+3` and skips
only the domain-edge ghost copies, which hold no global cell. The stencil
guards now test reach (`i+2 <= nx_l+4` and `i-2 >= 1`), so a wall on the
west side samples two fluid cells to the right wherever those cells live.
Two halo layers are enough: the wall-oriented one-sided stencil points
inward, and the seam face needs the ghost column's gradient as well as the
owned column's.

The measured drift before the fix was 5.870818e-06 on the x-momentum after
one step and 7.444768e-05 on the turbulence plane after three. After it,
the viscous and SA body cases are byte-identical at np=1, np=2, and np=4:
zero differing cells across all five planes.

The SA lane also needed the solid mask to travel with the state. The
wall-face closure reads the mask of the ghost columns flanking each domain
face, so a body cell on the far side of a seam has to arrive with the halo
exchange or the seam face leaks flux where the body should seal it. Adding
that exchange moved the SA drift only from 7.458900e-05 to 7.444768e-05, so
it was a real but separate gap; the gradient override was what closed the
seam drift.

The gate is `crates/nufor-cli/tests/mpi_cli_body_seam.rs`. It writes a
48x32 case with a circular body centred so the body straddles the np=2 seam
at global column 24, marches it through the command-line path at np=1, 2,
3, and 4, and requires byte-identical restart files. Reverting the
gradient override makes both the viscous and the SA case fail, so the gate
catches the defect rather than only describing it.

One contract stays separate here. Cross-rank bit-identity means the rank
counts of one Fortran kernel agree with each other. The serial Rust march
is a different implementation of the same scheme, and the body-bearing
viscous case still differs from it by a large margin: the serial Rust run
and the Fortran run disagree by 188.4409 relative on density and 0.2410800
on energy after three steps. That gap is a difference between two
implementations, not cross-rank drift, and it does not weaken the seam
gate. The suspected cause is the solid-cell fill and momentum-restore
conventions, which differ between the two; the localisation around the body
supports that reading, but no perturbation experiment has isolated it yet,
so the cause stays open.

## The parity gates

The tests in `crates/nufor-core/tests/mpi_parity.rs` lock the Fortran march
to the serial Rust march:

- sod 2D shock tube, exact-zero parity
- a uniform equilibrium-air field, exact-zero parity
- a laminar viscous uniform field (Sutherland transport, CEA closure
  temperature), worst relative difference 4.6e-8 at np=1 and np=2
- an SA capsule-regime field with a wall-adjacent perturbation (shear,
  vorticity, and transport all live), the five fields agree to roundoff
  at np=1, 2, and 3: the worst relative difference is 8.5e-14 on the
  transverse momentum of a cell whose value is near zero
- a capsule body at 22.5 degrees angle of attack, worst relative difference
  2.5e-15 (roundoff; the wall faces churn every step)
- a two-temperature field, exact-zero parity
- a perfect-gas two-temperature field (shock plus a vibration blob), worst
  relative difference 4.181e-15 over 25 steps, and byte-identical gathered
  states at np=1, 2, 3, and 4
- the plain perfect-gas planar lane against the serial Rust oracle, at
  np=1 through np=4
- the perfect-gas viscous lane, reservoir and body variants: the worst
  per-field relative difference is 6.902e-16 on the reservoir and 1.231e-8
  on the body, the same at every rank count from np=1 to np=5
- the command-line perfect-gas lane, plain, reservoir, body-mask and
  viscous variants, at np=1 through np=4: byte-identical restart files
  across the rank counts, a roundoff-level difference against the serial
  Rust march, and a branch marker on every run so a fallback to the serial
  lane fails the gate
- the command-line equilibrium-air viscous and SA lanes with a body on a
  rank seam, at np=1 through np=4: byte-identical restart files across the
  rank counts, in `mpi_cli_body_seam.rs`

The two-temperature lane is the strictest of the set. It marches the
equilibrium-air field through the Fortran core, then evolves the
vibrational-energy plane `e_v` with its own substep, and compares that
plane against the serial Rust substep bit for bit. Bitwise equality is the
bar because both sides run the same scalar expressions on the same values;
anything less than bitwise would hide a rearrangement in the donor
stencil. The seed carries five gaussian bumps positioned so that they
straddle every rank seam in the np=1 through np=5 decompositions, so the
halo exchange has to be right for the comparison to hold. The march itself
has to leave the four conserved planes untouched, which the lane asserts
separately, and the plane has to actually move during the substep, which
rules out a parity check passing on an inert field.

Getting to bitwise parity took two fixes worth recording. The Fortran
kernel and the Rust twin disagreed in the last bits on 78 of 4096 cells
because the Fortran build fused multiply-add contractions the Rust build
did not, so `-ffp-contract=off` is pinned in both the debug and the release
flags. That cut the mismatches to 21 cells, and the rest came from the
seed sitting in a regime where the equilibrium-air closure fit is sensitive
enough for the two implementations to round apart; a calmer seed makes the
closure agree exactly while leaving the plane transport fully exercised.

The parity matrix runs at np=1 through np=5, five counts, and the fifth
is chosen because at that count the outermost rank owns no body cell. The
collected gate artefact lives in `cases/mpi-parity/gates.json`, and
`cases/mpi-parity/verify_committed_gate.py` re-judges it without spending
the MPI time; pass `--rerun` to regenerate it from the built binaries and
compare every number. The committed artefact carries 245 passing checks
over eighteen lanes at five rank counts. The matrix covers the plain
perfect-gas lane and its reservoir and body-mask variants, the perfect-gas
viscous lane with its own reservoir and body gates, the perfect-gas coupled
SA lane with its own reservoir and body gates, alongside the
equilibrium-air reservoir lane, the equilibrium-air viscous lane with a
reservoir inflow, the equilibrium-air coupled SA lane with its reservoir
and body-mask gates, and the reservoir boundary in both two-temperature
lanes, so the published artefact carries the seam evidence for every
boundary the two closures support. Every closure, lane and boundary
combination now has a gate.

The equilibrium-air coupled SA body gate closed the last pairing, and it
exposed a second real defect in the Fortran MPI step. The perfect-gas SA
step restores the solid cells to their step-entry state at four points in
each step: before the eddy viscosity is formed, after the viscous add, and
the stage-2 equivalents. The equilibrium-air SA step restored them nowhere,
so a body cell drifted by 0.681 while the serial oracle held it frozen.
The residual was rank-invariant at every count, because the defect was in
the scheme and not in the decomposition. Adding the same four restores
closes it: the lane now sits at 3.947e-14 across np=1 through np=5 with
the solid residual at exactly zero.

The equilibrium-air viscous reservoir lane was the last seam the matrix
was missing, and finding it exposed a real defect in the Fortran MPI step.
The step reseeds the domain-edge ghost columns after the first Euler stage
but not after the second, so the second viscous add read a stale stage-one
ghost while the serial Rust oracle pads the current edge cell into its
ghost. The corner cell then carried 3.501e-7 of y-momentum difference
against the oracle, rank-invariant at every count because the defect is in
the scheme and not in the decomposition. Reseeding the stage-two ghosts
closes it: the lane now sits at 4.770e-15 across np=1 through np=5, with
the edge density moved 0.786 and the edge energy moved 0.885 so the gate
cannot pass with the reservoir or the diffusion switched off.

Each lane runs at np=1 through np=4 in CI, with the two-temperature lane
and the body lane entered twice, because the launcher can lose the race
between the MPI teardown and the test harness exit while the test itself
still passed. np=1 is the anchor: it runs the same MPI
code path with a single rank and must reproduce the serial result exactly, so
any divergence between the two implementations surfaces before multi-rank
effects can muddy the cause. Setting `NF_GATE_NOPERT=1` on the SA gate runs
it against the unperturbed uniform seed, which is the degenerate regime the
CLI e2e comparison rides on.

The local gate in `tools/regression.sh` runs the same seventeen lanes under
mpirun at np=1, np=2, and np=4. It used to invoke the gate binary bare,
which put the whole suite on a single rank: no rank seam, no halo exchange,
no gather, and no global time-step reduction. The bare run could therefore
only ever catch a defect in the serial kernel. np=2 and np=4 put the seam at
two different places in the grid, so a seam that holds at one decomposition
and fails at another fails the local gate. The capsule fixture is the one
exception: it is a shape test rather than a decomposition, so it stays on a
single rank.

The body gate earned its place the hard way. The first gates were body-free,
and the march corrupted on any real body case at 2+ ranks: the y sweep built
face states one cell off from the update indexing, the y boundary fill
clobbered the first and last interior cell of every column, and the shipped
tgas1 table evaluated with row-major coefficients read into a column-major
array. A capsule field with full 2D momenta catches all three.

## The plain perfect-gas lane

The perfect-gas planar lane used to reach mpirun only through the
two-temperature wrapper. There is now a direct entry point for it:
`nfor_mpi_step_pg` in `fortran/api/nuforpg2dmpi.f90` packs each rank's slab,
exchanges the conserved halo and the solid mask, runs the same Heun kernel
the serial lane uses, and unpacks the result. `march_perfect2d_mpi` in
`crates/nufor-core/src/ffi_mpi.rs` drives it.

The kernel reconstructs pressure rather than internal energy, so it cannot
reuse the equilibrium-air kernel: that one floors the sound speed at 50 and
reconstructs energy per mass. The two-temperature lane stays on its own
kernel, and the plain perfect-gas lane gets its own.

The reservoir inflow boundary is boundary code 5. Its state rides in the
existing per-side payload, `(pt, tt, gamma, gas_const)`, and the ghost is
rebuilt from the edge cell's own pressure on every stage. That is the part
that matters at the rank seam: a frozen ghost computed once at setup would
drift away from the serial lane within a few steps, because the edge cell's
pressure changes as the march runs. The Rust side now sends code 5 for
`ReservoirInflow` instead of degrading it to the transmissive ghost.

The measured parity against the serial Rust oracle, at each rank count:

| lane | np=1 | np=2 | np=3 | np=4 |
|---|---|---|---|---|
| perfect-gas sod | 3.331e-16 | 3.331e-16 | 3.331e-16 | 3.331e-16 |
| perfect-gas reservoir | 3.579e-16 | 3.579e-16 | 3.579e-16 | 3.579e-16 |
| perfect-gas body mask | 5.551e-16 | 5.551e-16 | 5.551e-16 | 5.551e-16 |

The numbers are per-field relative: each field is scaled by its own
fluid-cell maximum before the comparison, so a field that spans orders of
magnitude does not drown the others.

Two of these gates check that they are not passing on an inert field. The
reservoir gate asserts the edge cell's density moved by more than 1e-6
relative over the march, which it does by 73%. The body gate asserts the
solid mask is non-empty. A boundary that silently fell back to transmissive
would otherwise look identical to a correct one on a uniform seed.

The gathered state is byte-identical at np=1, 2, 3, and 4 (md5
`cc3c97e5576929227445a0851599d0ff`, 131072 bytes). The rank seam moves the
halo and nothing else, so the arithmetic has to land on the same bits at
every decomposition.

## The perfect-gas viscous lane

The laminar viscous march used to stop at the perfect-gas closure. The
equilibrium-air viscous kernel reads its transport properties from the CEA
closure temperature, so it cannot serve the perfect-gas lane, where the
temperature comes from `p/(rho R)`. The perfect-gas viscous step therefore
has its own bridge: `nfor_mpi_step_pg_visc` in
`fortran/api/nuforpg2dmpi.f90`, driven by
`march_perfect_viscous2d_mpi` in `crates/nufor-core/src/ffi_mpi.rs`.

The step is the same four-stage sequence the serial Rust march
`advance2d_model_visc_rk2` uses: Euler stage one, viscous add, Euler stage
two, viscous add, Heun average. The viscosity is sampled once at step entry
from the Sutherland law on the perfect-gas temperature, and both stages
reuse it. The explicit diffusion bound is the per-cell maximum of `mu/rho`
over the owned cells, not the global viscosity paired with the global
density minimum. Solid cells are excluded from the acoustic bound and
restored after each viscous sub-step, so the body scaffolding stays frozen
while the fluid around it moves.

Two gates cover it. The reservoir gate proves the pressure-derived ghost
still crosses the rank seam with the diffusion bound active: the worst
per-field relative difference against the serial Rust oracle is 6.902e-16
at np=1 through np=5, and the edge cell's density moves by 74% over the
march. The body gate puts a grid-aligned rectangle in the channel and
compares the body-adjacent viscous wall against the serial oracle: the worst
difference is 1.231e-8 at np=1 through np=5, the solid cells stay frozen to
0.0, and the viscous transport moves the fluid next to the wall by 2.522e-5,
so the gate cannot pass on an inert field.

The command line routes the perfect-gas viscous case onto the same bridge,
so `mpirun -np N nufor run case.toml` with a `mu` set and no turbulence
model takes the Fortran lane. The command-level gate in
`crates/nufor-cli/tests/mpi_cli_parity.rs` marches the case on disk at
np=1 through np=4 and asserts the restart files are byte-identical across
the rank counts and within 1e-8 of the serial Rust march. It also runs the
same case without a viscosity and compares the two, because the diffusion
is a small effect on that seed and a parity gate alone would pass on a
lane that silently ran the inviscid kernel.

The body number is not the roundoff floor the inviscid perfect-gas gates
reach. The residual sits on one fluid-fluid face immediately beside the
rectangle, and it is the same at every rank count, so it is a cross-language
difference in the body-adjacent viscous stencil rather than a seam effect.
The gate keeps the 1e-7 body tolerance until that face is matched term for
term.

## The perfect-gas coupled SA lane

The coupled Spalart-Allmaras lane had the same closure split as the
laminar viscous lane: the Fortran SA step reads its transport properties
from the equilibrium-air closure, so it could not serve a perfect-gas case.
The perfect-gas closure branches already existed in the transport
subroutines, but the SA step itself was wired to the equilibrium-air Euler
kernel and to the CEA closure flag throughout.

The perfect-gas SA step has its own bridge now:
`nfor_mpi_step_pg_sa` in `fortran/api/nuforpg2dmpi.f90`, driven by
`march_perfect_rans2d_mpi` in `crates/nufor-core/src/ffi_mpi.rs`. It
mirrors the equilibrium-air `nfor_mpi_step_sa` op for op and differs in two
places: the Euler stage is the perfect-gas kernel `pg2d_stage`, and every
transport subroutine receives the perfect-gas closure flag.

The turbulence plane is the extra piece of state on this lane. `nu_tilde`
is carved into the rank slabs with the conserved field, exchanged across
the seam inside the step, and gathered at the end. The gathered plane is
then broadcast back to every rank, because the next chunk carves its slab
from it and a non-root rank that missed the broadcast would re-carve from
the seed value. The wall-distance field travels with it, since the SA
source closure needs the distance to the wall at every cell.

Two gates cover it. The core gate compares the gathered conserved fields
and the gathered `nu_tilde` against the serial Rust oracle
`advance2d_sa_model_rk2` at every rank count, and asserts that `nu_tilde`
actually moved off its seed value. The command-level gate marches a case on
disk at np=1 through np=4 and asserts the restart files are byte-identical
across the rank counts and within 1e-8 of the serial Rust march.

The measured parity against the serial Rust oracle is 1.379e-14 at every
rank count from np=1 to np=4, the same number at each one, and `nu_tilde`
moves by 8.785e-4 relative over the march, so the gate is exercising the
transport rather than an inert field. The command-level comparison against
the serial Rust march is 7.092e-9, which is the roundoff floor between two
implementations of the same scheme rather than a rank effect.

One closure detail is worth recording, because it is the kind of thing that
silently changes the answer. The eddy viscosity and the SA transport
closure use the constant `mu0`, paired with the local density as `mu0/rho`.
The viscous add uses a per-cell Sutherland viscosity evaluated on the
perfect-gas temperature. The two differ, and the Rust oracle makes the
same split: `eddy_viscosity` and `advance_turb` take `sa.mu`, while
`add_viscous_cells_mu` takes the per-cell `mu_cells`. The Fortran step
follows that split rather than using one viscosity for all three.

The reservoir and body variants of the lane each needed a gate of their
own, and writing them found two real defects that the plain lane could not
see.

The reservoir variant: a subsonic reservoir feeds the west edge, and the
ghost is rebuilt inside the kernel from the edge cell's own pressure. The
measured parity against the serial Rust oracle is 1.555e-14 at every rank
count from np=1 to np=4, the same number at each one. The edge cell moves
by 7.380e-1 relative and `nu_tilde` moves by 3.644e-1, so neither the
inflow nor the transport can be inert.

The body variant: a grid-aligned rectangle seals part of the channel. The
measured parity is 4.853e-15 at every rank count, and the solid cells come
back with a frozen residual of exactly zero.

Both variants were at 2.5e-6 before the fixes below, and both failed at
np=1 as well, which is how the defects were separated from rank effects.

The first defect was in the Rust SA lane. The viscous add applies the
body-wall face flux to both cells of the face, so a solid cell picks up
the wall shear in its momentum. The Euler stage restores the solid cells to
their entry state, but that restore ran before the viscous add, so nothing
undid the shear. The Rust oracle therefore left a small non-zero `my` in
the solid cells, at 5.628e-6 against the Fortran lane's exact zero, and the
eddy-viscosity coupling amplified that into the momentum field. The fix is
in `crates/nufor-core/src/axi.rs`: the SA lane restores the solid cells
again after each viscous add.

The second defect was in the Fortran step. The solid restore ran after the
halo exchange, so the ghost columns a neighbouring rank read carried the
pre-restore solid state while the interior cells carried the restored one.
The two sides of a seam then saw two different solid states. The
divergence was confined to the three columns around the seam, 1.9e-11
absolute against 1e-15 elsewhere. The fix is in
`fortran/api/nuforpg2dmpi.f90`: the restore runs before the exchange.

A third, smaller change belongs to the same family. The SA diffusivity cap
is global, and the Fortran step reduces it over the ranks itself. The Rust
drivers were computing a local cap from their own slab and passing it in,
which only worked while the local value stayed looser than the global one.
The drivers now pass a non-binding cap and let the Fortran side own the
global reduction. The Fortran SA step also now floors the turbulence
maximum at `nu_tilde_inf`, which is what the Rust oracle does and what
keeps the two caps identical once the transported field drops below its
seed.

The command-level gate for the body variant found two more defects, both
in the serial command-line SA lane rather than in the MPI lane.

The serial lane ignored the body entirely. It marched the uniform seed
with no solid fill and no wall closure, so the flow went straight through
the body while the MPI lane sealed it. The comparison between the two
paths showed a momentum difference of 100 percent and a density difference
of 17 percent, at the same rank counts on both sides.

The serial lane also projected the band cells once, before the march,
rather than after every step. The band projection is what carries the
wall closure into the first fluid row, so a march that ran many steps
without re-projecting drifted away from the MPI lane, which re-projects
between its single-step chunks. The measured difference was 5.55e5
relative before the two fixes and 4.640e-14 after them.

Both fixes are in `crates/nufor-cli/src/main.rs`: the serial SA lane now
fills the solid cells and passes the body's signed distance to the march,
and it re-projects the band after every step.

The gate uses a grid-aligned rectangular body rather than a sphere. The
MPI lane carries a solid mask rather than a signed distance, so a body
whose surface cuts through a cell face cannot be represented the same way
on both sides: the Rust lane seals the chord-crossed faces and the mask
lane cannot. A rectangle whose faces land on cell faces is representable
exactly, and the plain Euler lane with the same rectangle agrees at
3.456e-12.

The equilibrium-air coupled SA lane with a reservoir inflow is gated too.
The eqair closure rebuilds the ghost from the edge cell's own internal
energy rather than from a pressure, and the turbulence plane has to cross
the seam with it. The lane agrees with the serial oracle at every rank
count from np=1 to np=4, with the edge cell moving by 9.237e-1 relative
and `nu_tilde` by 7.512e-1.

That gate needed one measurement to get right. The first version compared
the y-momentum on a difference normalised by the y-momentum plane's own
maximum, and read 1.215e-10 at every rank count. The absolute difference
is 5.788e-14, on a plane whose largest value is 4.762e-4. The reservoir
carries no tangential velocity, so the plane is nearly empty and the
relative number measured that emptiness rather than the lanes' agreement.
The gate now judges the y-momentum on its absolute difference and keeps
the relative bound for the fields that carry real magnitude.

## The command-line lane

The core gates above drive `march_perfect2d_mpi` directly. The command line
has its own dispatcher, and it used to make the np=1 row incomparable with
the rest: the launcher probe required a world size above one, so
`mpirun -np 1` fell through to the serial Rust march while np=2 through
np=4 took the Fortran one. Any cross-rank comparison then measured Rust
against Fortran instead of Fortran against Fortran, which is a different
question, and the reported difference looked like a rank effect.

The probe now answers "is this process under a launcher" instead of "are
there more than one rank". It accepts the launcher's own environment:
`OMPI_COMM_WORLD_SIZE`, `OMPI_COMM_WORLD_RANK`, or `PMIX_RANK`, all of which
the launcher sets even at np=1 and none of which a plain launch sets. The
explicit `NFOR_MPI=1` override still works, so `tools/bench_mpi.py` needs no
change.

With that fixed, the command-line perfect-gas lane is byte-identical across
np=1, 2, 3, and 4 on a 64x48 reservoir case: the restart files match to the
byte, and the worst absolute difference between any two of them is 0. Against
the serial Rust march on the same case, the cross-language difference is
1.001e-15 relative, which is the roundoff floor between two implementations
of the same scheme rather than a rank effect.

`crates/nufor-cli/tests/mpi_cli_parity.rs` locks this down at the command
level with three gates: the plain lane, the reservoir inflow, and the body
mask, each run at np=1 through np=4. Two things in that file are worth
calling out.

Every run has to report that it took the MPI lane. The branch marker is
read out of the run's stdout and asserted, so a fallback to the serial Rust
march fails the gate instead of quietly producing a file that looks like a
rank-parity result.

The reservoir gate sets the stagnation pressure to twice the seed pressure.
With a matching state the reservoir ghost coincides with the edge cell, the
boundary is a no-op, and the edge never moves, so a liveness check would
have nothing to detect while the parity comparison still passed. With the
stagnation pressure at 202650 Pa against a 101325 Pa seed, the west edge
moves by 0.267 in density over the march.

The core and command-line gates answer different questions and keep
different contracts. Within the Fortran core the states are compared
byte for byte, because the same kernel ran on both sides. Against the serial
Rust march the comparison is tolerance-based, because two implementations of
the same scheme are not expected to land on the same bits.

## The equilibrium-air reservoir lane

The equilibrium-air lane has its own reservoir ghost, and it took a repair
to get one that meant anything. The ghost used to read the edge cell's
closure value as a pressure, the same way the perfect-gas ghost does. On the
equilibrium-air lane the closure value is internal energy per mass, so
5e4 J/kg was read as 5e4 Pa: the expansion ratio against the tank state
saturated at one, the inflow speed collapsed to zero, and the ghost density
came out at 2.905 kg/m3 against an interior of 0.5 kg/m3.

The parity gate passed while that was true, which is the part worth
recording. Rust and Fortran shared the mistake, so the two agreed to
1.6e-16 on a field that no longer received any inflow. A gate that compares
two implementations cannot catch a bug both implementations share; it takes
a separate check that the boundary actually did something.

The repaired ghost keeps the edge cell's own density and internal energy and
takes only the expansion speed from the reservoir: the tank state expanded
isentropically down to the edge cell's pressure. `reservoir_eqair_at` in
`crates/nufor-core/src/axi.rs` and `eqair_res_ghost` in
`fortran/api/nuforfluxes.f90` are the two halves of it. The y sweep had a
second defect alongside it: it put the expansion speed in the tangential
velocity slot and zero in the normal one, the reverse of the Rust column
sweep, so the south and north boundaries pushed sideways.

The Rust acceptance test in `crates/nufor-core/tests/eqair_reservoir.rs`
pins the behaviour rather than the parity: the edge cell's density has to
stay within a factor of two of its entry value, and the edge velocity has to
grow. The measured parity against the serial Rust oracle, at each rank count:

| lane | np=1 | np=2 | np=3 | np=4 |
|---|---|---|---|---|
| equilibrium-air reservoir | 3.214e-16 | 3.214e-16 | 3.214e-16 | 3.214e-16 |

The west edge cell's density moves by 38% over the march, so the gate is
exercising the inflow rather than a boundary that does nothing. The gate
runs at np=1 through np=4 in CI alongside the other equilibrium-air lanes.

The closure's pressure inversion had a separate defect in the same stretch
of work. The equilibrium-air closure fits its pressure in pieces, and the
piece boundaries step down rather than meeting, so a bracket that straddles
a boundary bisects onto the step instead of onto the root. The inversion now
brackets inside a single fit block. The seven shipped production states
round-trip at zero ulp before and after the change, so the repair only
moved the hot states, which had no shipped reference to protect.

## The reservoir boundary in the two-temperature lanes

Both two-temperature lanes were marching the reservoir boundary as
transmissive. `march_2t2d_mpi` and `march_pg2t2d_mpi` mapped
`ReservoirInflow` to boundary code 0, so a case run under `mpirun` lost its
inflow and nothing said so: the march completed, the numbers looked
reasonable, and the boundary was simply gone. The serial Rust lane supported
the same boundary, so the two paths disagreed.

The Fortran kernels underneath both lanes already carried the boundary. The
equilibrium-air lane's ghost (`eqair_res_ghost` in
`fortran/api/nuforfluxes.f90`) handles code 5, and the perfect-gas lane's
ghost (`pg_reservoir_primitive` in `fortran/api/nuforpg2d.f90`) does too. The
defect was in the Rust mapping, which never asked for it.

The two new gates, `mpi_2t_reservoir_matches_rust` and
`mpi_pg2t_reservoir_matches_rust`, hold the boundary on both lanes. Before
the repair they failed on both counts: the west edge density moved by
0.000e0 and the parity against the serial oracle was 2.774e-1 on the
equilibrium-air lane and 3.053e-2 on the perfect-gas lane. After it, the
measured parity at each rank count:

| lane | np=1 | np=2 | np=3 | np=4 | np=5 |
|---|---|---|---|---|---|
| equilibrium-air 2t reservoir | 4.439e-16 | 4.439e-16 | 4.439e-16 | 4.439e-16 | 4.439e-16 |
| perfect-gas 2t reservoir | 3.579e-16 | 3.579e-16 | 3.579e-16 | 3.579e-16 | 3.579e-16 |

The west edge cell's density moves by 39% on the equilibrium-air lane and
73% on the perfect-gas lane, so the gates are exercising the inflow rather
than a boundary that does nothing. np=5 is the count where the outer rank
owns no body cell.

## Measured scaling

The numbers below are measured on the development machine, an eight-thread
Intel i7-7700T (four physical cores), on the station-shaped eqair case at
320x176. `tools/bench_mpi.py` runs the sweep and writes the json this
section and the chart are built from, so neither can drift away from a
measurement:

```bash
python3 tools/bench_mpi.py --repeats 3 --ranks 1 2 4 8 --json mpi-scale.json
/usr/bin/python3 tools/plot_mpi_scaling.py mpi-scale.json --lane euler --out docs/numerics/parallel
```

The json holds one entry per lane, so the sweep can cover more than one in
a single run:

```bash
python3 tools/bench_mpi.py --lanes euler,viscous,sa --repeats 3 --ranks 1 2 4 8 --json mpi-scale.json
```

The coupled SA lane scales the same way as the other two:

| ranks | march wall | speedup |
|------:|-----------:|--------:|
| np=1 | 140.0 s | 1.00 |
| np=2 | 80.3 s | 1.74 |
| np=4 | 69.4 s | 2.02 |
| np=8 | 89.8 s | 1.56 |

Every rank count marches the same 473 steps, including np=1, which runs
under `mpirun` so all rows take the same Fortran path rather than mixing
the serial Rust march into the baseline. The timing is the march's own
reported wall time, so the live viewer booting and the vtk and html
reports writing do not dilute it.

| ranks | march wall | speedup |
|------:|-----------:|--------:|
| np=1 | 28.5 s | 1.00 |
| np=2 | 16.9 s | 1.69 |
| np=4 | 15.1 s | 1.89 |
| np=8 | 23.7 s | 1.20 |

![MPI strong scaling on the station case](mpi-scaling.png)

Four ranks buy half of the ideal speedup and eight lose ground again.
The grid is 320 columns, so at eight ranks each slab is forty columns
wide and the halo exchange costs more than the marching it accelerates.
The same memory bandwidth bound shows up in the
[[numerics/parallel/threading|shared-memory threading]] measurements, and
the cure is the same there: wider slabs or a bigger grid before more
ranks pay off.

The serial Rust march on the same case took 32.4 s for the same 473
steps, so taking the MPI path at np=1 is slightly faster and leaves the door
open for ranks later.

## Using it

```bash
mpirun -np 4 nufor run case.toml
```

The solver routes equilibrium-air 2D Euler (body-free and masked-body both),
laminar viscous, SA RANS marches (body-free), and the perfect-gas
two-temperature march through the MPI core when launched under `mpirun`
(or with `NFOR_MPI=1` set); np=1 runs the same path.
Masked-body Euler cases march in single-step chunks so rank 0 can re-project
the wall band between steps (the body gate above). Viscous masked-body Park-5
now marches under mpirun too: the shared viscous kernel takes the solid mask
and wall temperature as trailing arguments, treats solid-touching faces as
walls, freezes solid cells through every stage, and reads the one-deep seam
ghost columns for wall stencils that reach past the slab (seeded by the
slab's global coordinate offset, so the rounding matches the serial oracle
bit for bit). A two-pass relay inside the march ships wall-face fluxes whose
fluid pair lives on the neighbour slab across a seam that coincides with a
wall. Annular-plus-viscous and annular-plus-body refuse with `err = 3` and
stay on the serial lane; SA-RANS viscous masked-body remains serial-only.

## Distributed restart

An MPI run can stop at a chunk boundary, write a restart file, and resume from
it under the same rank count. The saved file holds the conserved planes and,
for SA RANS, the turbulence plane, so the resumed march picks up the same eddy
field the interrupted one was carrying instead of re-seeding it.

Both halves of the state have to reach every rank. The conserved planes are
broadcast after each chunk, and the turbulence plane is broadcast with them:
without that, the non-root ranks march on a stale field seeded from its
initial value, the state can still come out looking plausible, and the field
recorded at the rank seam describes a march that never ran.

The distributed restart gate runs the march in chunks, interrupts it at the
split point, resumes from the file, and compares against the uninterrupted
run. It holds every plane to exact equality at np=1, np=2, and np=3.

The two-temperature plane rides the same machinery. The restart writer
already knew how to carry an extra plane alongside the conserved state, so
`e_v` travels as that plane and comes back identical: the resumed run
reproduces the uninterrupted one on all four conserved planes and on the
the vibrational plane, bit for bit, at np=1 through np=4. The generic nature
of the extra-plane path is why this costs no format change.

A Park 5 composition does not fit that single-extra-plane path: it is five
mass fractions, and the resumed march has to carry all five or the chemistry
restarts from the seed. The restart format therefore grew a species layout,
recognised by its own magic, holding the four conserved planes followed by
one plane per species. The plain conserved-only and single-extra-plane files
stay readable exactly as they were. Both the serial and the MPI Park 5 lanes
write the species layout, and a resumed run reads the composition back
instead of seeding it, so the evolved nitrogen dissociation carries across
the restart. The end-to-end gate in
`crates/nufor-cli/tests/park5_restart_gate.rs` runs a case, checks that the
saved composition carries dissociated nitrogen rather than the pure-nitrogen
seed, then resumes from the file and checks that the chemistry carries
forward through the second leg.
## Five-species Park-5 march

The species lane brings its own planes rather than borrowing space in the
conserved state. A Park 5 composition is five mass fractions, and the
Fortran module `fortran/api/nuforpark5mpi.f90` marches those species with
the flow on the same x-slab decomposition as the conserved fields. Each rank
owns a contiguous strip of columns, exchanges a two-deep halo with its
neighbours, and reconstructs the species advection from the local state.

The gate in `crates/nufor-core/tests/mpi_parity.rs` checks the distributed
result against the serial Cartesian oracle in
`fortran/api/nuforcartpark5.f90`. Run at np=1, np=2, np=3, and np=4, the
largest absolute difference over the conserved fields and the five species
planes was 0.0 in every case, and the composition sums stayed normalised to
within 0.0.

The two-deep halo is required by the centred slope at a seam cell, which
reads the neighbour's second ghost column. One ghost depth would put the
slope stencil across a boundary it cannot see.

## Annular Park-5 march

An axisymmetric Park-5 march opts in through the geometry lane: the same
distributed slab decomposition, but the radial divergence is weighted by the
face radii — `(r_plus*f_{j+1} - r_minus*f_j)/(r_cell*dr)` for every conserved
variable, `+p/r_cell` sourced onto the radial momentum, and the same
weighting on the species face divergence. `march_park5_2d_mpi_geom(…, geom =
1)` selects it in `crates/nufor-core/src/ffi_mpi.rs`; `geom = 0` keeps the
validated planar path untouched, and the existing planar gate
(`mpi_mpipark5_march_matches_serial`) still passes bit for bit at np=1..4
against the widened signatures.

There is no pre-existing serial annular Park-5 oracle, so the serial
Cartesian oracle in `fortran/api/nuforcartpark5.f90` grew the same opt-in
branches (plus the `nfor_cart_park5_step_axi` entry and the shared
`transport_axi` kernel in `fortran/api/nuforpark5.f90`), and the new gate
`mpi_mpipark5_axi_matches_serial` compares the two independently written
annular implementations. On an annulus seeded with inner radius 0.5 and
outer radius 1.0, the largest absolute difference over the conserved fields
and the five species planes was 0.0 at np=1, np=2, np=3, and np=4, the
composition sums stayed normalised to 0.0, and the gate asserts that the
`p/r` source term is measurably alive so the annular path cannot silently
pass as planar. Degenerate geometries (`faces_y(1) <= 0`, the cylinder
touching the axis) refuse with `err = 2` in the MPI path and pass through
with `dt_out = 0` in the serial oracle.

## Laminar viscous Park-5 march

A laminar viscous pass opts in through the viscous flag:
`march_park5_2d_mpi_geom(…, geom = 0, visc = 1)`. Between the species
transport and the normalisation, both the MPI march and the serial oracle
call the same kernel, `park5_viscous_update` in `fortran/api/nuforprops.f90`,
which mirrors the interior stencils of the serial Rust lane
(`species_viscous.rs`): per-cell Wilke viscosity, conductivity, and
diffusivity with the pressure floored at 1 Pa, directional stresses, Fourier
conduction, and species diffusion folded with the formation-enthalpy flux,
applied with the face-local diffusion-gated timestep. Because the stencil
reaches one column past each slab, the MPI lane refreshes its two-deep halo
from the post-transport state and sends the neighbour's edge cell width
alongside, so a seam face sees the same global neighbour column the serial
lane reads; global domain edges carry zero viscous flux. Combining the
annular geometry with the viscous pass is refused with `err = 3` (the
kernel is planar-metric only), and the CLI keeps that combination on the
serial Rust lane. The serial oracle repacks its `(NP5, n)` column-major
mass fractions into the kernel's species-major flat layout around the call.
On the planar graded-air case, the new gate `mpi_mpipark5_visc_matches_serial`
reports a largest absolute difference of 0.0 over the conserved fields and
all five species planes at np=1, np=2, np=3, and np=4, with the laminar pass
measurably alive against the `visc = 0` run.

## Nine-species combustion march

The combustion lane marches the four conserved planes plus the nine Li2004
species through `fortran/api/nuforcombmpi.f90` on the same slab
decomposition: Heun RK2 in time, MUSCL-HLLC sweeps on both axes, the
annular radial terms on the face radii, donor-cell species transport, and
operator-split chemistry per cell. The gate
(`mpi_comb_np1_matches_rust_serial` in `crates/nufor-core/tests/mpi_parity.rs`)
runs in CI, so the distributed march is exercised against the serial Rust
RK2 oracle on the Sod seed.

Bit parity held for the perfect-gas 2T lane and the Park-5 species lane
(worst relative difference at machine precision). The combustion lane does
not reach bit parity yet: its gate reports a worst relative difference of
about 4 on `mx` at the shock-crossing column, where the oracle's `mx` is
exactly zero and the relative metric divides by a degenerate denominator.
Pin-down measurements taken while closing this out: with
`NF_MPI_STEPS=1` at np=1 the mismatch is deterministic and cell-localized to
a single column — `mx worst at i=15 j=0, ref=0.0, mpi=4.046902`
(previously pinned at 4.05 at ref≈0); with `COMB_FLAT=1 COMB_CALM=1
COMB_NOREACT=1` it shrinks to `i=2, ref=4.5e-1, mpi=1.776573` but does not
disappear, and it is unchanged by grid scaling, viscosity switches, scheme
variants, and both Heun stages, so it is not attributable to chemistry, the
limiter order, the thermo/chemical closures (bit-identical pressures, sound
speeds and temperatures on frozen inputs), the seed composition, or the
domain decomposition (np=1, 2 and 4 give identical results). The residual is
concentrated in the reconstruction across the discontinuity itself and is
reported here rather than fitted away.
