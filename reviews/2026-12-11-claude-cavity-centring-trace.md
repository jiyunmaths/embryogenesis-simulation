# Cavity centring trace (exploratory, not registered) — 11 December 2026

Question before designing a water-entry-site test: is the cavity's central position set by mechanics,
or by the model's guard that keeps a body off the embryo surface (rejected steps, plus the
`body_sites *= .97` nudge towards the centre in `BodyCavity.move`)?

Method: replay of inner-cluster-v1 base-early for histories 1315 (clean) and 1311 (flagged),
counting nudges and recording the largest body's depth each step
(`reviews/2026-12-11-claude-cavity-centring-trace.py`; traces in
`output/benchmarks/cavity-centring-trace-exploratory/`). The replays reproduce the registered runs'
rejected-step counts (0 and 1,114).

## Water entry in the model

The pump enters a body as one number (the membrane-weighted share of faces belonging to outer cells,
`pump_gate = "polar"`), and a body has one pressure. Where water enters therefore changes how
fast a body fills and which contact opens first, not where the body goes. Its position comes from
the tension balance in `relax_enclosed`.

## Result

| history | nudges t 9–12 | 12–18.6 | 18.6–28 | 28–34.5 | depth at t 9.5 / 12.5 / 18.5 / 34.5 |
|---|---|---|---|---|---|
| 1315 | 10 | 0 | 0 | 0 | 0.51 / 0.21 / 0.10 / 0.03 |
| 1311 | 9 | 38 | 99 | 1,341 | 0.45 / 0.25 / 0.14 / 0.04 |

- The body is born off-centre (depth 0.45–0.51). In 1315 it reaches depth 0.10 by 64 cells with no
  nudge after t = 11 and no rejected step, so centring is mechanical. The ten early nudges (each
  ×0.97) account for part of the first fall, 0.51 → 0.26.
- In 1311 the body presses against the surface from t ≈ 12, and the guard holds it in on every step
  late on (30 nudges per step after t ≈ 30). The final depth is the same as in 1315.
- So neither the water-entry site nor the guard decides the end position; the tension balance
  centres the cavity. A rule that moves the cavity must change that balance or the tissue around
  it.
