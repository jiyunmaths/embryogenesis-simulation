# Accumulated ERK exposure buffers short interruptions and delays GATA6-high calls

**14 December 2026.** Compared the faster adaptive marker clock with the same clock plus one ERK-exposure variable in history 1313. Both rules received identical recorded ligand trajectories and divisions. The existing GATA6-induced commitment feedback stayed active in both. The exposure variable changed how quickly GATA6 responded to ligand and left the fixed-ligand equilibria unchanged. [Protocol](mouse_blastocyst_erk_exposure_protocol.md)

## Formation under untreated signaling

At 64–89 cells, accumulation reduced the whole-embryo GATA6-high fraction by **6.85 percentage points**. The NANOG-high fraction stayed at **29.61%**. More cells remained unresolved by the native marker classifier during this window.

| Marker rule | NANOG-high | GATA6-high | Unresolved |
|---|---:|---:|---:|
| Faster clock alone | 29.61% | 67.50% | 2.90% |
| Faster clock plus ERK exposure | 29.61% | 60.65% | 9.74% |

The means use 56 saved frames with 64–88 cells. Twenty-four frames have two strictly inside cells, eight have one and 24 have none. Every scored inside cell is GATA6-high with either rule. The older trajectory already favors GATA6 in both compartments. The result therefore tests this mechanism on one matched input and leaves the NANOG-heavy balance of the newer hybrid model unresolved. The 0.75 normalized coexpression proxy increases from 1.15% to 4.37% across all cells, and the 1.0 proxy increases from 0% to 0.82%. These thresholds have no fluorescence calibration. [Faster hybrid comparison](mouse_blastocyst_marker_timing_assessment.md)

At 32–63 cells, the overall GATA6-high share also drops from 33.70% to 31.56%. Each frame has two to five inside cells. In that small cohort, GATA6-high drops from 42.73% to 36.99% and NANOG-high changes from 2.35% to 3.36%.

## Response to short interruptions

The intervention removed extracellular ligand drive for 0.5 model units. At withdrawal, the GATA6 drop relative to each rule's sham was **55% smaller** with accumulation in the early pulse and **67% smaller** in the later pulse. At the end of the next 0.5 units, average deficits were nearly the same.

| Pulse starts at | Scored time | Cells | Mean GATA6 drop with faster clock | Mean drop with exposure state | Cells with a different label from sham, clock / exposure |
|---|---|---:|---:|---:|---:|
| 16.625, 64 cells | Withdrawal | 68 | 2.958 | 1.324 | 18 / 11 |
| 16.625, 64 cells | 0.5 after withdrawal | 72 | 1.221 | 1.233 | 16 / 11 |
| 19.0, 80 cells | Withdrawal | 84 | 3.502 | 1.141 | 15 / 6 |
| 19.0, 80 cells | 0.5 after withdrawal | 88 | 0.958 | 0.960 | 10 / 6 |

Marker changes are means in native concentration units. At the four scored times, label changes relative to sham consist of GATA6-high becoming unresolved or unresolved becoming NANOG-high. Four mothers divide during each pulse and four during each recovery. In the early pulse the same two families have two NANOG-high daughters and the same six have two GATA6-high daughters from their first saved post-division frame through the end of follow-up. In the later pulse the same four families keep NANOG-high. Three keep GATA6-high with the clock alone, and two with accumulation. The available post-division follow-up varies across birth batches. The later pulse has no strictly inside cells to score. These are simulated responses to ligand interruption.

## Replay qualification and limits

The source audit reproduces **9,856 of 9,856** native labels with both interpolants. It misses the original full-trajectory concentration gate of 0.00002. The maximum absolute errors are about 0.00035 with cubic interpolation and 0.00316 with PCHIP. All six outcome comparisons pass the amended gate. The two interpolants give identical labels with a maximum disagreement of 0.00251 normalized marker units. Radau and DOP853 give identical labels with a maximum disagreement of 0.00000244 normalized units. These checks change the interpolation or integrator on the same recorded geometry. The 90–119-cell window and the other four histories only have interval-end ligand samples. Their reconstructions fail the registered accuracy gate, leaving those comparisons open.

The exposure state acts as a delay. During an interruption it continues to drive GATA6, and after ligand returns it takes time to build back up. That combination explains why it softens the immediate drop while leaving the later mean deficit similar. These results support short-term buffering as a testable effect of the extra state. The older trajectory offers no evidence that the state brings GATA6-high cells forward, and a comparison in the newer hybrid model would require recording its per-cell ligand throughout the intervals.

[Replay runner](../benchmarks/mouse_blastocyst_erk_exposure.py) · [Scored output](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-erk-exposure-v1/summary.json) · [Marker traces](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-erk-exposure-v1/dense_marker_traces.json.gz)
