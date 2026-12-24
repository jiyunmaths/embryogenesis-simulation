# A switched family retains its profile under its untreated ligand history

Starting at withdrawal (t = 27), each pulsed mother sensed the ligand of her own untreated counterpart. At division, each daughter began sensing the ligand of the corresponding untreated daughter. This gave pulsed and untreated cells the same subsequent ligand input while preserving the intracellular state each had reached. Other cells continued to sense their own evolving ligand.

| Pulse to one mother at t = 24 | Mothers switched at withdrawal | Families with both daughters retaining the switch through t = 36 | Daughters that returned to the pre-pulse profile |
|---|---:|---:|---:|
| High ligand to an N-high mother | 32/32 | 32/32, both G-high | 0/64 |
| Low ligand to a G-high mother | 32/32 | 32/32, both N-high | 0/64 |

Each row includes 16 addresses under each sign of the initial cue. The same 32 addresses were challenged in both directions in one simulated tissue. Counts are reported once across the two numerical clocks. The mother was still switched immediately before division in every family. Both daughters retained the induced profile at birth and at every saved reading through t = 36. A separate check of all 9,516 regular daughter readings on each clock confirmed the classifications. The untreated counterparts retained the original profile throughout the same window.

The change in ligand exposure was measurable. For every target family the largest absolute log difference between the sham and ordinary post-pulse ligand was between 0.076 and 0.119, rounded. Relative to ordinary post-pulse sensing, G-high daughters from N-high mothers had a median 6.5% more G and 22.1% less N at t = 36. N-high daughters from G-high mothers had a median 2.9% more N and 11.1% less G. The median is over the 64 daughters per pulse direction on the refined clock.

The pulse-induced change in the extracellular signal was dispensable for retention through one division. Two marker profiles persisted in address-matched families receiving the same ligand history. Within the model, this is evidence that an inherited intracellular state carries memory over the observation window. Whether either profile persists after ligand removal, over further divisions, or in independent developmental histories remains open.

## Numerical checks

The untreated reference ran alongside each challenged preparation. The solver matched the local sham concentration at both integration stages on the interpolated 120³ geometry. The model continued to secrete, transport, take up and degrade endogenous ligand in every arm. All ordinary-sensing trajectories reproduced the archived primary concentrations exactly at the saved readings. The replay and ordinary arms also started withdrawal with identical concentrations. Halving the chemistry step, thinning the ordinary geometry knots twofold, and repeating on the other mechanical clock preserved every scored daughter classification. The maximum absolute log difference in scored daughter concentrations between mechanical clocks was 0.00168, below the registered tolerance of 0.01.

[Registered protocol](zygote_sham_ligand_replay_protocol.md) · [Per-family records on the refined clock](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-cell-sham-ligand-v1/oblique_refined/primary.json) · [Paired numerical checks](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-cell-sham-ligand-v1/comparison.json) · [Experiment code](../benchmarks/stage_response/zygote_sham_ligand_replay.py)
