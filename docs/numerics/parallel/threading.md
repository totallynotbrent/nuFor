---
title: Shared-memory threading
---

A 2D finite-volume step is embarrassingly parallel: each row's vertical-face
flux and each column's horizontal-face flux depend only on that strip's own
cells and the boundary condition, so all of them can be computed concurrently.
Rust has no OpenMP pragmas, but `std::thread::scope` supplies the same
shared-memory parallelism with data-race safety enforced at compile time.

Every planar lane the solver ships is sharded this way, and every one of them
reproduces the serial answer bit for bit at any thread count. The thread count
changes the schedule, not the arithmetic.

## The lanes that shard

The four production planar marches take `numerics.threads` and shard it:

- **Euler.** The model-aware flux builder computes the x-face rows and the
  y-face columns in separate thread groups, then the per-cell divergence update
  is applied in cell order.
- **Viscous.** The x-face and y-face viscous fluxes are computed in thread
  groups over disjoint face sets. The y-face loop was the last serial holdout;
  it now shards over contiguous column blocks, which keeps each worker's slice
  of the column-major flux arrays contiguous. The viscosity and heat conduction
  terms are then applied to the cells in canonical order.
- **SA.** The transport equation's per-cell right-hand side is a single
  closure evaluated over disjoint cell slabs. The `nu_tilde` update and the
  positivity clamp are applied afterward in cell order.
- **Body-masked.** The wall-flux enforcement pass shards over the flux rows for
  the x pass and over the flux columns for the y pass. Each worker owns a
  disjoint set of faces, and the mirror solve reads only the step-entry state.

The pattern is the same in all four: read-only stencil work in parallel into
per-cell or per-face scratch, then a fixed-order pass applies the results. The
second pass is what buys bit identity. A parallel reduction or a parallel
in-place update would change the summation order and the answer with it.

## Measured scaling

Release build, 384 by 384 mesh, 40 steps, EqAir closure, best of three runs.
The host has eight logical CPUs.

Euler:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 7.92 s | 1.00 |
| 2 | 5.95 s | 1.33 |
| 3 | 5.85 s | 1.35 |
| 4 | 5.57 s | 1.42 |
| 5 | 5.10 s | 1.55 |
| 6 | 4.95 s | 1.60 |
| 7 | 4.77 s | 1.66 |
| 8 | 5.20 s | 1.52 |

Laminar viscous:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 10.75 s | 1.00 |
| 2 | 8.41 s | 1.28 |
| 3 | 7.54 s | 1.43 |
| 4 | 7.49 s | 1.44 |
| 5 | 7.01 s | 1.53 |
| 6 | 6.69 s | 1.61 |
| 7 | 6.74 s | 1.60 |
| 8 | 7.27 s | 1.48 |

SA coupled:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 32.24 s | 1.00 |
| 2 | 29.15 s | 1.11 |
| 3 | 27.74 s | 1.16 |
| 4 | 27.17 s | 1.19 |
| 5 | 28.97 s | 1.11 |
| 6 | 28.70 s | 1.12 |
| 7 | 28.82 s | 1.12 |
| 8 | 29.24 s | 1.10 |

Body-masked Euler:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 9.63 s | 1.00 |
| 2 | 6.73 s | 1.43 |
| 3 | 6.49 s | 1.49 |
| 4 | 6.10 s | 1.58 |
| 5 | 5.80 s | 1.66 |
| 6 | 5.69 s | 1.69 |
| 7 | 5.45 s | 1.77 |
| 8 | 5.32 s | 1.81 |

The gains flatten out around four to six threads, which is where the
machine's physical cores run out. The body-masked lane keeps climbing to
eight because the wall-flux pass has the most work to hand out. The SA lane
gains the least because most of its time is the closure work between the
transport steps, and that part is not sharded.

These timings are noisy at the thread counts where the machine is already
saturated: run them on an otherwise idle box, and take the best of three.
The committed table was measured that way on 2026-12-01.

Reproduce the table with:

```
nufor bench-threads --nx 384 --ny 384 --steps 40 --threads 1,2,3,4,5,6,7,8 --repeats 3
```

The harness prints a parity column next to each row. It compares the final
field against the single-thread run on exact bits, so a lane that lost
floating-point identity would show `DIFFERS` rather than a speedup. Every
row of the four tables above reads `exact`, so all 32 measurements reproduce
the single-thread answer bit for bit.

## The parity gate

`crates/nufor-core/tests/parallel_planar.rs` holds four gates, one per lane.
Each marches a case at one, two, four, and eight threads and asserts the
conserved fields and the SA field match the single-thread result on their
exact bits.

CI runs all four as a blocking step. The local regression gate and the local
CI mirror run them too.
