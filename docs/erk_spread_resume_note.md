# erk-spread-v1: interruption and resume

Claude, 18 December 2026, 16:16. This is a deviation record for `erk-spread-v1` (protocol
`docs/erk_spread_protocol.md`, registered 09:39:40). The protocol itself is pinned and unchanged.

## What happened

At about 16:06 the study's two workers were killed from outside. They were stopped when the Claude Code
process that launched them exited: the background task's output ends in "[killed]". This was not a model
failure.

**At that point:**
- **Saved, clean (6 runs):**
  - `spread_control` 1502, 1503, 1504;
  - `spread_fgf4_half` 1501, 1502, 1503.
- **Saved, failed (1 run):** `spread_control-1501`, which failed at t = 12.5 on the pocket-body division fit
  ("Constrained power-cell fit after a division with bodies failed"). It stays a failed run, as the protocol
  requires.
- **Lost in progress (2 runs):**
  - `spread_control-1505`, at t = 19.56, 88 cells;
  - `spread_fgf4_half-1504`, at t = 23.31, 116 cells.

  Their last progress files are kept in the output folder under `interrupted-2026-12-18/`.
- **Not started (6 runs):**
  - `spread_fgf4_half-1505`;
  - all five `spread_gata6_half` runs.

No outcome had been read.

## What was done

On the user's instruction ("Resume the 8 runs"), the new file `benchmarks/erk_spread_resume.py` does the
following:
- **Checks** that the 41 pins and the reference runs still match the registration.
- **Runs** only the 8 jobs with no saved file, using the registered runner's own `task`, 2 workers and nice 19.
- **Leaves the saved runs alone.** It records their sha256 before the resume and checks them after.
- **Scores** with the registered scorer once all eight are done.

The two interrupted runs restart from t = 0, because the model has no checkpoint. The same seed and code
should reproduce the same trajectory, up to the GPU gradient agreement of about 1e-8.

The workers now run fully detached (`setsid -f`) and are no longer tied to a Claude session. They share the
GTX 1080 Ti with one worker of Codex's `frozen-lead-size-v1`. Record: `resume.json` and `resume.log` in the
study's output folder.

## Reading

The failed run is not rerun. Item S1 ("all 15 runs clean") is therefore already false. The pinned verifier is
run on the final `summary.json` as planned.
