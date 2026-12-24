# Window-hold symmetry breaking: assessment

> **Review note, 20 November:** The original narrative and registered scoring
> below are retained for provenance. The `common` profile is spatially
> uniform: at source 0.00516 its Radau path stays uniform, while BDF develops
> contrast, as in the unseeded control. Four *spatially nonuniform* profiles
> split in both solvers; “every seeded case” and “noise-independent” below
> must not be read as solver-independent symmetry breaking from an exactly
> uniform state. Actual ligand exceeding a fixed-input fold's numerical value
> does not establish traversal of that fold by the coupled dynamical state.
> The maintained-source result is not autonomous identity. See the
> [current evidence and qualification status](results_ledger.md).

Claude session, 16 November 2026. This assessment covers the
[registered protocol](identity_window_hold_protocol.json). The design came
after the result of Codex's `identity-high-source-ramp-v1`; it was registered
and pinned (`archive/study-launches/2026-11-16-identity-window-hold/`) before
any window-hold path was run. The circuit, ligand parameters and full ligand
dynamics are unchanged from the parent. Everything is in uncalibrated model
units. There is no noise, mechanics or division.

## Why the high-source ramp could not break symmetry

The high-source ramp did carry ligand past the fixed-input fold (t ≈ 58–60).
The population then went uniformly to G, and seeds never grew. A
pseudo-arclength continuation of the clamped branch through its fold shows
why:

- The shared-pool transverse eigenvalue crosses zero at the fold
  (u = 0.0051241, F = 0.066281). The uniform branch then keeps going with u
  still rising, and its own instability follows at u ≈ 0.005203.
- That leaves a window of width about 8e-5 in source where the uniform state
  is stable but cell-to-cell differences grow.
- The 0.008 ramp rises by 8e-5 per time unit, so it crossed the window in
  about one time unit, at transverse rates of at most 0.075.
- The seeds had already decayed by about 300× before reaching the window. In
  the saved time series the contrast grew only about 2× during the crossing.

## Results (72 of 72 integrations succeeded; minimum state 0.083)

**The slow ramp lands on the predicted uniform states.** At t = 500, for
hold 0.00516: G 1.6747 against 1.6746 predicted, N 0.7509 against 0.7513,
F 0.066248 against 0.066252.

**The measured growth rates match the computed eigenvalues:**

| Hold u | Context, seed | Fitted rate | Predicted |
|---|---|---:|---:|
| 0.00505 | shared, any non-uniform seed | −0.0300 | −0.0297 |
| 0.00516 | shared, any non-uniform seed | **+0.0239** | **+0.0240** |
| 0.00516 | ring, alternating (m = 8) | −0.0133 | −0.0131 |
| 0.00516 | ring, long wave (m = 1) | −0.0324 | −0.0325 |
| 0.00530 | ring, long wave | −0.095 | −0.0951 |

**Symmetry breaks only in the shared pool, and only inside the window.** At
u = 0.00516 every seeded shared case splits into two stable states:

- **G-committed:** G ≈ 1.97, N ≈ 0.085.
- **Coexpressing:** G ≈ 1.61–1.66, N ≈ 0.79–0.87.

Ligand then settles below the fold (F 0.06589–0.06626), which re-stabilises
the coexpressing cells. The split follows the seed pattern:

- Alternating seed: 8 G of 16.
- Long-wave seed: 5 G of 16.
- Unseeded BDF run (round-off): 3 G of 16. The Radau unseeded run stayed
  exactly uniform.

So the shared ligand feedback stabilises a range of proportions rather than
regulating one. No N-dominant cells form. Below the window, above it, and in
the ring at every hold, all perturbations decay.

**The registered type rule did not separate the two states.** It counts
G − N > 0.5 as G-type, and that also covers the coexpressing state
(G − N ≈ 0.7–0.9). Under the registered rule every case therefore reads "16 G,
not mixed". The two-state description above is post hoc, from the saved
per-cell finals. The registered "mixed" readout is reported as it came out.

## Forecast scoring (registered probabilities)

| Item | p | Outcome |
|---|---:|---|
| Uniform state within 2% of prediction at t = 500 | 0.80 | true |
| Shared 0.00516 rate within 30% of 0.024 | 0.65 | true (0.0239) |
| Shared 0.00516 mixed in at least 4 of 5 seeded profiles (registered rule) | 0.55 | false; the split is G vs coexpressing, which the rule cannot see |
| Shared 0.00505: no mixing, contrast decays | 0.90 | true |
| Shared 0.00530: no mixing | 0.85 | true |
| Ring: no mixing at any hold | 0.75 | true |
| Unseeded 0.00516 breaks from round-off | 0.70 | BDF yes, Radau no |
| N fraction in 0.25–0.75 if mixed | 0.50 | not applicable |

## Interpretation

This is the first deterministic, noise-independent symmetry breaking in this
circuit with full ligand dynamics. It happens exactly where the linear
analysis says it should. The limits are equally clear:

- **The window is narrow.** It is about 8e-5 wide in an uncalibrated source,
  around 1.6% of the source level, and a ramp passing through it at the
  registered speed misses it.
- **The outcome is G vs progenitor-like, not G vs N.** The proportion is not
  regulated; it is set by the seed pattern.
- **Contact-coupled (ring) signalling at conductance 0.0825 suppresses the
  instability entirely.**

The result supports a sharper hypothesis to test next: biologically, FGF4
must be held near the window (or the window widened) for this route to
operate. A slow, feedback-limited ligand rise is one candidate. Within the
current model, one-step emergence of three types (G, N and progenitor) is not
supported. The data are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-window-hold-v1/`
(`cases.json` and per-case arrays). There has been no independent audit yet.
