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
| 1 | 7.85 s | 1.00 |
| 2 | 6.57 s | 1.19 |
| 3 | 5.01 s | 1.57 |
| 4 | 4.65 s | 1.69 |
| 5 | 4.88 s | 1.61 |
| 6 | 4.71 s | 1.67 |
| 7 | 4.47 s | 1.76 |
| 8 | 4.48 s | 1.75 |

Laminar viscous:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 10.47 s | 1.00 |
| 2 | 11.08 s | 0.94 |
| 3 | 7.54 s | 1.39 |
| 4 | 7.03 s | 1.49 |
| 5 | 8.08 s | 1.29 |
| 6 | 8.74 s | 1.20 |
| 7 | 7.08 s | 1.48 |
| 8 | 7.45 s | 1.40 |

SA coupled:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 37.00 s | 1.00 |
| 2 | 32.23 s | 1.15 |
| 3 | 31.44 s | 1.18 |
| 4 | 29.46 s | 1.26 |
| 5 | 28.60 s | 1.29 |
| 6 | 28.33 s | 1.31 |
| 7 | 28.10 s | 1.32 |
| 8 | 28.31 s | 1.31 |

Body-masked Euler:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 8.49 s | 1.00 |
| 2 | 7.67 s | 1.11 |
| 3 | 7.14 s | 1.19 |
| 4 | 4.59 s | 1.85 |
| 5 | 4.43 s | 1.91 |
| 6 | 4.26 s | 1.99 |
| 7 | 4.44 s | 1.91 |
| 8 | 4.35 s | 1.95 |

Two threads are slower than one in the viscous lane. The work per step is
small enough that the thread spawn and join cost more than the split saves.
The plateau sits near four threads, which is where the machine's physical
cores run out.

The SA lane gains the least because most of its time is the closure work
between the transport steps, and that part is not sharded.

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
