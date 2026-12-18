# Explicit Sequential chunk0 and chunk12 repair

This supplement to `ServerSubmissionPolicy.md` implements the user's
2026-11-04 request to repair the two remaining failed Sequential combinations.
It applies only to `sequential_vaccination_transition/v2_restart_repair0_12_r1`.
All filesystem, authentication, finite-resource and scientific requirements
remain in force. It authorizes no cancellation, automatic retry, or alteration
of existing jobs, scientific sources, original outputs or prior repair outputs.

The predecessors are `38504771_0` (v5, R0=2, cumulative infections) and
`38504771_12` (v6, R0=2, cumulative infections). Their B validation and frozen
vaccination are already accepted. Each new C repair adopts those exact B bytes
and the complete original C epoch4, retaining the full original search history.
Two finite synchronous local passes use incumbents, frozen-grid neighbors,
original baselines and original DE endpoints, with `local_maxiter=800`, followed
by a fresh independent audit of the whole C grid. This is the method used by
the completed chunk24 repair; its success does not guarantee these two repairs.
No failed-audit candidate is adopted. All distinct starts, zero numerical
failures, exact fixed B and unchanged scaled-gap limits of `1e-6` remain required.
Warnings remain visible; smoothing and claims of global optimality are excluded.

Use only the new configuration, manifest, repair-pair entry points and exclusive
`{outputs,logs}/sequential_vaccination_transition/v2_restart_repair0_12_r1/`
owners. The original restart and chunk24 manifests, their pinned code and the
manifest-pinned `SequentialRepair24.md` remain unchanged. Ordinary
`sync_to_server.ps1 -AdditiveManifest` deployment uses an exact allowlist, protects
all predecessor pins, previews transfer and verifies publication. A conflicting
existing destination stops deployment; additions do not authorize overwrites.

Submit the complete six-task chain once:

```text
held adoption-preflight -> repair-C0  --+
                       -> repair-C12 --+-> validate-cells -> aggregate -> validate-aggregate
```

Each edge is `afterok`. The two compute tasks may run concurrently; their finite
CPU, memory and wall requests are separate. Inspect current partition and direct
resource limits, then verify all six accepted job IDs, paths, resources, holds
and dependencies before releasing only the held preflight. Requested wall
limits are ceilings, not estimated completion times. No foreground polling loop,
automatic retry/requeue, implicit cancellation or repeated release is permitted.

Final scientific acceptance maps 33 original chunks (all except0,12,24), the
already repaired24, and the two newly repaired chunks0/12 under their own
manifests. Require 42 individual successful physical tasks: original preflight1,
33 original computes, prior repair24 preflight and compute2, and all six new
tasks. Every required task must be `COMPLETED/0:0`; all mixed cell and aggregate
gates must report zero errors. The three original failed computes and six old
cancelled post-stages retain their actual states and are not success prerequisites.
The old 40-task and repair24 41-task synchronizers cannot accept this new mapping.

`repair_pair_sync --receipt <complete-new-released-record>` checks this mapping
once on a user-requested inspection. The user has paused automatic monitoring;
new repair authorization does not resume it. After complete remote acceptance,
synchronize only the exact accepted final-result/provenance/log inventory,
verify local hashes and aggregate, then render36 unsmoothed figures under
`figures/tmp/sequential_vaccination_transition_v2_restart/`. Plot receipts belong
to `analysis_pipeline/logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/`.
Detailed search and audit histories remain on the server. Read any nonempty
stderr before explaining or accepting it. Record queue, compute, validation,
aggregation, synchronization, plotting and CPU/node-hour costs; count each
physical allocation once, retain the three failed predecessor costs separately,
and leave unknown values unknown.
