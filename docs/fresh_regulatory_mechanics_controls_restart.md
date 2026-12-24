# Initial-signature serialization recovery

The [matched mechanics stage](fresh_regulatory_mechanics_controls.md) first
launched at 18:24 EDT on 30 October 2026 and stopped before integration.
Its extra cross-branch initial-state check compared a live lineage dictionary
with integer keys against JSON's string keys. At the actual grid-120 initial
state, the only mismatch was `{0: ''}` versus `{'0': ''}`; JSON-normalizing
the live signature gives exact equality, including every array hash and random
state. This is a bookkeeping failure, not a changed starting condition.

Preserve the original failed root, protocol, launch, log, sources and tests.
The restart wraps those pinned workers, coordinator and auditor. Its only
comparison change is JSON normalization of signature keys, matching the existing
within-branch paired-clock convention. No array tolerance, scientific gate,
equation, GPU backend, parameter, scope or output window changes. Check equality
before integrating, and test both live-versus-serialized signatures and an actual
grid-120 initial state against the saved baseline.

All six originally planned GPU paths and twenty-four CPU references remain
pending; no completed simulation is discarded. Save the restart to
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-mechanics-controls-restart`.
The new protocol also pins the failed attempt and exact execution adapter.
