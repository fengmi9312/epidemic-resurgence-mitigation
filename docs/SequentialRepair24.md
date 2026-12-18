# Explicit Sequential chunk24 repair

This narrow supplement to `ServerSubmissionPolicy.md` implements the user's
2026-11-03 request to repair the failed Sequential combination. It applies only
to `sequential_vaccination_transition/v2_restart_repair24_r1`. Filesystem,
authentication, finite-resource, submission acceptance and scientific rules in
the main policy continue to apply. It authorizes no cancellation or changes to
existing jobs, original results or shared deployed numerical code.

The predecessor is `38504771_24`, profile v7, R0=2, cumulative infections. Its
accepted B validation and frozen vaccination bytes are reused. C starts from
the complete original epoch4 and retains all original search history. Two
finite synchronous local repair rounds use current incumbents, frozen-grid
neighbors, original baselines and original DE endpoints, with local_maxiter800.
No candidate from the failed audit is adopted. A fresh independent whole-C
audit replays all retained candidates and uses the final grid. Zero numerical
failures, full distinct-start coverage and scaled gaps at most1e-6 are mandatory.
No smoothing or global-optimality claim is allowed.

Use only the new configuration, manifest, repair modules and exclusive
`{outputs,logs}/sequential_vaccination_transition/v2_restart_repair24_r1/` owners.
The ordinary `sync_to_server.ps1 -AdditiveManifest` path permits a finite exact
list of new repair files, two isolated sync/plot support modules,
and the two already pinned original/Joint released receipts as provenance.
Existing destinations must match exactly. All files
pinned by both concurrently running manifests remain unchanged. The two
receipts contain metadata, not executable code; they do not bypass deployment.

Submit the full five-job chain once:

```text
held adoption-preflight -> repair-C24 -> validate-cells -> aggregate -> validate-aggregate
                                      ^
                       original0/3/12 still unfinished at submission
```

Each edge is `afterok`; the new validator additionally waits for the exact
remaining original elements, never the failed original array parent. Verify
all five accepted job IDs, resources, paths, holds and dependencies before
releasing only the new preflight. Inspect live partition/queue/direct limits;
no admission depends on undocumented inherited limits or idle-core reservation.
Record finite resource ceilings as ceilings, not runtime estimates. No automatic
retry/requeue/cancellation is permitted.

The new full acceptance maps35 original chunks (all except24) and one repaired
chunk24. Require original preflight, all35 original compute tasks and all five
new tasks individually `COMPLETED/0:0`, plus zero-error science and aggregate
gates. The old failed24 and blocked original post-stages keep their real states;
never describe the original40-task chain as successful. The new validator checks
the35 original results with their original manifest and repaired24 with its
new manifest and adoption lineage.

The dedicated `repair24_sync` client checks this exact mixed mapping once per
wake, transfers an explicit accepted subset with hash verification, checks the
local aggregate, and renders36 unsmoothed figures at the user-designated
`figures/tmp/sequential_vaccination_transition_v2_restart/`. Detailed original
and repair histories remain remote. Count physical allocations once, retain
the failed predecessor's costs separately, and preserve unknown accounting.
Nonempty stderr must be read and explained before completing synchronization.
Only after complete results, plots and real costs are recorded may the
Sequential automation be deleted.
