# Does a pocket move inward beyond its growth, and can the smaller e2 pocket overtake the larger one?

**Neither e1 nor e4 shows a material excess of inward movement on an uninterrupted pocket track.** In e1 two missed detections interrupt the onset-to-peak track. In e4 the cavity followed to the peak comes from the smaller of two pockets visible at 05:24. **In e2, a sufficiently strong local source can reproduce the time of overtaking. None of the 216 tested combinations reproduces the two volume trajectories.** This retrospective comparison uses three mouse embryos. Parameter settings, image thresholds and repeated frames describe sensitivities within those embryos. [Registered decisions](../archive/study-reviews/2026-12-02-pocket-growth-hydraulics/protocol.md)

![Two panels comparing cavity position with expansion and two comparing the e2 simulation with the movie](../archive/study-reviews/2026-12-02-pocket-growth-hydraulics/pocket_comparison.png)

## e1 and e4 tracking

We tracked enclosed fluid regions through 16 stacks each for e1 and e4 using the e2 rules and the corrected acquisition assignments. Each pocket needed a mutually unique spatial overlap with the next image. For each uninterrupted track, the growth benchmark uses the measured pocket volume and visible tissue size to estimate how far inward the center would move if its outward tip held a fixed position relative to the tissue. The prediction starts afresh on a separate track. A negative residual means the measured center went farther inward than predicted. The prespecified margin for a material excess was 0.10 visible-tissue radii. The benchmark uses the observed volume at each time and does not forecast its growth. [Image tracking measurements](../archive/study-reviews/2026-12-02-pocket-growth-hydraulics/growth.json)

| Embryo and uninterrupted track | Observed shift | Growth prediction | Residual | Measured outer-edge shift |
|---|---:|---:|---:|---:|
| e1 original pocket, 01:40–02:40 | −0.133 | −0.158 | +0.025 | −0.014 |
| e1 pocket ending at peak, 04:10–04:40 | −0.027 | −0.043 | +0.016 | −0.005 |
| e4 original pocket, 04:54–05:24 | −0.010 | −0.026 | +0.016 | +0.011 |
| e4 smaller pocket at 05:24 followed to peak at 08:24 | −0.365 | −0.378 | +0.012 | −0.032 |

**e1.** At 03:10 and 03:40 the primary segmentation found no enclosed pocket. In a diagnostic registered after tracking, 99.4% and 98.3% of the expected fluid region was dark and connected to the bottom imaging plane. The masks on either side of the 90-minute interval overlapped across 70.5% of the smaller one. If they represent the same pocket, the full shift was −0.292 radii against −0.347 predicted, a residual of +0.055. The gap prevents a continuous identity assignment. For the late uninterrupted track, the residual was +0.014 to +0.017 across the three thresholds.

**e4.** At 05:24 the original pocket was 4.34 pL and a second pocket was 1.38 pL. Thirty minutes later the 6.59 pL enclosed region overlapped the smaller pocket in 1,406 voxels and the original pocket in zero. At the former leader’s site, 81.9% of the expected region still had dark signal connected to the bottom imaging plane. Its true volume and time of disappearance are unknown. This is a change in which pocket was measurable. The peak pocket remained uniquely traceable over the next three hours. Its residual ranged from −0.010 to +0.034 radii across thresholds. Both registration frames gave the same identities. [Missing-detection diagnostic](../archive/study-reviews/2026-12-02-pocket-growth-hydraulics/gap_checks.json) · [Diagnostic protocol](../archive/study-reviews/2026-12-02-pocket-growth-hydraulics/gap_protocol.md)

The original Stage 5 result of 3/3 qualifying November embryos shifting inward is correct for the *largest detected pocket at each frame*. The underlying tracks differ. e1 has a gap, e2 has a confirmed crossover between co-visible pockets, and e4 loses the old leader at the image boundary while a second pocket grows. None supplies a continuous same-pocket demonstration of excess inward movement from the registered onset to peak. The November images also have incomplete tissue coverage. [e2 tracking](blastocyst_e2_pocket_tracking_assessment.md) · [Coverage and acquisition assignments](blastocyst_november_continuity_assessment.md)

## e2 hydraulics

At 08:35 pockets A and B held 10.40 and 2.73 pL. B was still smaller at +5 min and larger at +30 min. Both remained detectable at +60 min. We reduced the archived power-network equations to two communicating pockets using their regularized pressure and area-dependent water source laws. The reference length was 10 µm and the primary time scale was 6.67 min per model unit, both taken from earlier work. The imaged centers started 51.97 µm apart. The nominal calculation uses the smaller pocket's 17.35 µm diameter as a width scale and assumes a 50 nm aperture. The hydraulic connection, its length and aperture, and the pressures were unmeasured. [Archived hydraulic equations](blastocyst_power_network_protocol.md) · [Independent time mapping](blastocyst_stage5_prediction_protocol.md) · [Slit assumptions](dumortier_drainage_assessment.md)

| Nominal case | First time B exceeds A, minutes after 08:35 | A / B at +30 min (pL) | A / B at +60 min (pL) |
|---|---:|---:|---:|
| Movie | >5 to ≤30 | 6.10 / 16.05 | 2.86 / 32.24 |
| Passive exchange | None by 60 | 10.57 / 2.56 | 10.76 / 2.37 |
| Uniform pumping | None by 60 | 12.21 / 3.24 | 14.21 / 3.82 |
| 8× pumping per area in B | 31.52 | 12.12 / 11.52 | 13.88 / 30.69 |
| 16× pumping per area in B | 14.55 | 12.04 / 30.83 | 13.67 / 116.21 |

The 12 arms, nine assumptions about the connection and two time scales gave 216 scenarios. With equal material properties, the two pockets obey identical equations at equal volume. Uniqueness of the solution preserves their initial ordering under passive exchange and uniform pumping. With the primary clock, 7/108 scenarios passed the timing and visibility rule, all with 16× pumping in B. These include the disconnected control, so the timing alone gives no evidence for a connecting channel. Six of 108 scenarios passed with the slower clock, again all with 16× pumping. At some stronger conductances a lower tension in B also produced an in-window crossover, but A drained below the 0.25 pL visibility threshold by +60 min. No scenario placed both pockets within their measured segmentation ranges at all four post-start readings. Those ranges represent sensitivity to segmentation, not statistical confidence intervals. [All trajectories and scores](../archive/study-reviews/2026-12-02-pocket-growth-hydraulics/hydraulics.json)

### Why timing can agree while volumes fail

- **With baseline pumping in both pockets, there is too little total inflow.** At a fixed total volume the two spherical pockets have their greatest combined surface area when their volumes are equal. Even giving them that maximum area at every instant, with undiminished baseline pumping, bounds their combined volume at **18.26 pL** after one hour (16.42 pL with the slower clock). The smallest observed combined volume across thresholds was **25.80 pL**. This bound holds for any conservative exchange and tension contrast in the two-pocket equations.
- **With the nominal connection, A cannot drain fast enough.** The maximum of the model's regularized pressure law bounds how much water A can lose through this path. Even dropping the pressure in B to zero and omitting A's positive water source leaves **at least 9.03 pL** in A after an hour. The largest segmented value for A was **5.39 pL**. Adjusting only B's pumping cannot close that gap.

A more discriminating measurement would be the exchange capacity or outward drainage of A during reinflation, together with a bound on the water supplied to the pair. Additional pockets, a changing conduit and exchange with surrounding tissue remain possible. This single event constrains water balance. It cannot identify the biological source of B's gain.

The next test quantified the two pockets’ net rates and compared stronger direct exchange with an outlet from A. [E2 drainage and crossover assessment](blastocyst_e2_drainage_assessment.md)

## Verification

Radau and BDF agreed on every timing and volume classification. Maximum discrepancies were 0.0000037 pL and 0.0000078 min. An independent implementation in physical minutes reproduced all 12 nominal arms with DOP853 and numerically integrated the pump sources. The image audit reconstructed 104 pair decisions and recounted all 14 primary pairwise intersections in the two onset-to-peak windows. Eight existing regression tests passed. [Verification record](../archive/study-reviews/2026-12-02-pocket-growth-hydraulics/audit.json)

From the repository root, set `PYTHONPATH=.` and run `growth.py` and `hydraulics.py` in parallel in the [study directory](../archive/study-reviews/2026-12-02-pocket-growth-hydraulics/). Then run `verify.py`, `gaps.py` and `figure.py`. The JSON outputs are written to the project data4 benchmark directory `blastocyst-pocket-growth-hydraulics-v1`.
