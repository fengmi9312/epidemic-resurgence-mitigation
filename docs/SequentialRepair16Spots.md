# Sequential chunk-16 spot repair contract

This supplement defines the isolated `v2_restart_repair16_spots_r1` follow-up
for zero-based chunk 16 (`v6`, `R0=5`, deaths). It does not modify, cancel, or
replace the active chunk-0/12 repair chain or any existing result.

## Scientific scope

The visually irregular core is initial screening indices 45 through 65 and
vaccine-budget indices 14 through 35. One complete orthogonal/diagonal grid
cell is added on every side, so the computed target is exactly indices 44–66 by
13–36: 552 cells. Every cell outside that rectangle remains byte-identical to
the accepted original chunk-16 compact result. Accepted vaccination is reused
byte-for-byte and cannot be selected or changed by the downstream NPI search.

The search objective is deaths only. Spatial neighbors supply deterministic
starting policies; spatial smoothness, visual appearance, interpolation, and
secondary objectives never rank or select a policy. An updated cell is
published only when a fresh strict evaluation improves the original scaled
death score by more than `1e-10`. Exact ties and smaller changes retain the
original policy.

## Finite search and independent audit

The first pass combines wide multi-start local optimization with two independent
differential-evolution runs. A complete frozen result grid is then used for one
synchronous propagation pass; a cell never sees a partially updated neighbor.
The final audit uses a fresh evaluator, different deterministic seeds, its own
wide starts, local optimization, and two new differential-evolution runs. Audit
candidates are never adopted. A cell fails acceptance if the independently
found primary-objective improvement exceeds the unchanged scaled-gap limit
`1e-6`, if any numerical evaluation fails, or if a changed policy does not
strictly improve deaths under the fresh audit evaluator.

Finite search does not certify global optimality. The receipts therefore keep
`global_optimality_certified=false`, `secondary_selection_applied=false`, and
`visual_smoothing=false`.

## Scheduler graph and resources

The complete held dependency chain is:

```text
held preflight[1]
  -> strong search[12]
  -> freeze search[1]
  -> synchronous propagation[12]
  -> freeze propagation[1]
  -> independent audit[12]
  -> hard validation[1]
```

This is 40 physical scheduler tasks. Each 12-element parallel stage is throttled
at 12 and each element owns exactly 46 target cells. Search, propagation, and
audit request 48 CPUs and 180 GiB per element: all 552 cells in a wave can run
as cell-level workers concurrently, while the 576-CPU allocation leaves two
CPUs per element for its parent process and orchestration overhead. Serial gates
have smaller finite allocations. All requested wall limits are ceilings, not
completion estimates.

The submitter must inspect the active partition, direct account CPU and submit
limits, all visible user jobs, the completed original chunk-16 allocation, and
the active chunk-0/12 repair. It submits the entire chain while preflight is held,
verifies all 40 allocations, resources, paths, array coverage, and dependencies
once, and only then releases preflight. Submission, release, retry, requeue, or
cancellation is never automatic after an ambiguous or failed operation.

## Acceptance and delivery

Hard validation requires all 552 search, propagation, and audit records; exact
fixed-B hashes; zero numerical failures; strict primary-death improvement for
every replacement; audit gap at most `1e-6`; and byte-identical cells outside
the target rectangle. The isolated repaired chunk is not silently substituted
into the already-running full-grid chain. A later explicit mixed-result gate
must pin this chunk owner before it can replace original chunk 16 in final
aggregation, synchronization, or figures.
