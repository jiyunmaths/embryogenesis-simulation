# Complete regulatory checkpoints: bounded restart qualification

## Purpose and scope

Qualify saving and restoring the accepted regulatory mechanical system before
using endpoints in a daughter-response experiment. This is an exact-reproduction
exercise on history 1101, not new scientific evidence or a new history. The
previous endpoint-fields files contain only diagnostic fields and cannot be
promoted to restart files by filling missing quantities with zeros.

Add a separate opt-in checkpoint adapter. Inherit the accepted mechanics,
regulatory integration and division methods unchanged. Keep all previously
pinned sources and outputs intact. Use PyTorch arrays and the existing custom
CUDA kernels on the designated GTX1080Ti; run full-grid paths sequentially.

## Required state

The versioned NPZ format stores phase fields and phase carry, legacy diagnostic
chemical concentrations and their corrections, polarity, target volumes, IDs,
parents, due times, lineage, active cleavage rings and all random streams.
It also stores both regulatory integration paths' N/G/ligand amounts, addition
corrections, production/loss budgets and their corrections, initial ligand total,
inherited secretion/uptake capacities, kinetic parameters, clock, graph and
volumes, accumulated numerical diagnostics and realized division maps. Feedback
coefficients, ramp origin/duration and the fixed-polarity-drive convention are
preserved through explicit adapter provenance. Native geometry epochs and
both kinds of division records are retained, including one-knot epochs between
simultaneous events. Saving does not synchronize or otherwise mutate the live
host object.

Only the named new loader accepts this schema. It rejects diagnostic files,
old inheritance files, missing mandatory fields, invalid numerical state,
wrong source provenance and disagreement between reconstructed geometry and
saved regulatory geometry. Entering from an accepted inheritance start is a
separate explicit conversion, followed by declared regulatory initialization;
restoring an evolved regulatory file never reinitializes its budgets/corrections.

## Registered comparison

Replay four accepted paths: batched no-feedback control and combined-feedback
patterned preparation, each at dt=0.001875 and 0.0009375, t258–270. This covers
batched non-driving regulation and a single driving preparation. It does not
qualify every future kinetic setting, cell count or hardware configuration.

At elapsed 0.15, 0.6, 1.2, 1.275 and 4.5, save the uninterrupted path, restore a
second object, compare all authoritative arrays byte-for-byte, then advance
both for sixteen steps with equality checked after every step. These checkpoints
cover the switch-on ramp, active cleavage, the first abscission boundary and
32-cell continuation. Preserve all clocks, random states, division and geometry
records, feedback metadata and cumulative accounting. Record the actual number
of cells and active divisions at each checkpoint rather than assuming a stage.
At elapsed 12, save and restore the full endpoint and require immediate exact
state equality; do not extend the registered scientific window.

The uninterrupted replay must also match all 161 accepted observations, every
realized event and the complete endpoint phase/carry arrays. The inherited
physical gates remain active. Full numerical equality to the accepted path is
required, not tolerance-based proximity; reference ODE integrations need not
be repeated when the observed trajectories and native geometry are identical.
Compare the complete native geometry record as well. The saved-data audit will
check exact native arrays, endpoint fields, events and observations against the
accepted outputs and will verify new checkpoint hashes and source provenance.

Stop on any mismatch and preserve its evidence. Do not reconstruct omitted state,
loosen equality requirements or silently fall back to the legacy loader. Existing
atomic-write tests, new state/diagnostic rejection tests and actual GPU prefixes
precede the full replays. Save all durable new data under `regulatory-checkpoint`
on data4, including full endpoints for subsequent declared interventions.

## What follows

Only after this qualification passes, finalize a bounded daughter-response
protocol. Match the recipient's geometry, neighboring regulatory states,
extracellular ligand and capacities while varying the target's intracellular
N/G state. Include native-copy shams, reciprocal recipient contexts and explicit
no-division controls; preserve the distinction between matched initial context
and context that is allowed to evolve afterward. Prefer a cheap frozen-network
screen before selected moving confirmations. No new biological assay starts
automatically from this checkpoint coordinator.

Invocation (new output root required):

```bash
python archive/study-reviews/2026-10-29-regulatory-checkpoint/run.py prepare
python archive/study-reviews/2026-10-29-regulatory-checkpoint/run.py run
```
