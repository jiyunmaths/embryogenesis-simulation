# Live 3D geometry with the qualified implicit solver: run failed (v1)

Claude session, 5 December 2026. Assessment of `blastocyst-live-implicit-maintenance-v1`. It was registered at 22:20:03 EST and run once at 22:21. [Protocol](blastocyst_live_implicit_maintenance_protocol.md) · [Runner](../benchmarks/blastocyst_live_implicit_maintenance.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-live-implicit-maintenance-v1/`.

## Result

**No answer. All four live runs failed with the same bug in my runner, and nothing is scored.**

- **The exact-switch check passed again.** At t = 43 the switched state equalled the v4 checkpoint, and the first implicit interval matched v4's to 0.0.
- **Every live run then failed** with `RecursionError: maximum recursion depth exceeded`, at the first cell-movement step after the first implicit interval:
  - dt 0.5 and dt 0.25, each at hydraulic steps 0.005 and 0.0025;
  - each had reached t = 42 in the archived prefix and had integrated its first post-switch interval.
- **No live run reached a branch file,** so the reproduction check to t = 43 could not be applied. The runner therefore scored nothing, as registered.
- **I saw no live-geometry outcome.** The failing interval's rows were held in memory and lost with the error.

## Cause (diagnosed outside the study, in a debug rerun of one job)

- **The archived loop patches the model during the run.** Its driver (`donor-only-replenishment/run.py`, line 125) replaces the model's `hydraulic`, `move` and `pocket_readout` with the Motion object's own methods for the duration of the run.
- **The Motion stores "original" model functions at construction.** In `all-pocket-necks/run.py` (line 155) it keeps `self.original = {hydraulic, move, local_pressure, pocket_readout}`. Its `move` later calls `self.original["move"]`.
- **My runner built the continuous-wetness Motion inside the run.** It did so at t = 43, while the patches were active. So the new object's `original["move"]` was the patched model function, which is the Motion's own `move`.
- **The result was a self-call.** `move` → `original["move"]` → the same `move`, and so on until Python's recursion limit.
- **v4 never hit this.** Its `setup` builds the same object before any run, where `original` holds the real functions.
- **My switch copied the wrong field.** `original` is one of the keys my switch takes from the new object rather than the old one, following v4's excluded-key list. The old live Motion's `original` was captured before the patches and is correct.
- **The build check could not catch it.** It stops after the first implicit interval, before the first geometry update. My build record noted that the geometry update was not exercised.

The debug traceback shows the cycle: `persistent move → moving-constrained move → all-pocket-necks move → original["move"] → persistent move …`.

## What follows

- **The fix:** keep the live Motion's `original` dictionary at the switch.
- **The build check should then be extended** past the first geometry update, so it exercises `move`, contact extraction and the remap once before stopping.
- **This needs a new version (v2) of the study.** v1 has run once and its pinned runner stays as it is. A v2 would reuse v1's protocol with one amendment (the fix and the longer check) and register afresh. v1's failure stays on record.
- **No physics conclusion can be drawn from v1.**
