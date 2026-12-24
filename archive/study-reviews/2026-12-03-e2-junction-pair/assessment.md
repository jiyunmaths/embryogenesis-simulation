# Can an opening junction explain the e2 drainage event?

**Transfer through the opening junction matched the measured range of A's shrinkage and placed the crossover inside the observed interval. Of the scenarios tested, only the one that supplied the measured water gain and fitted B's stiffness matched both pocket rates and the crossover. That fit predicted that A would refill after unloading, while the movie showed continued drainage.**

## The water balance in the movie

At movie minute +5, pocket A contained 10.01 pL and B contained 4.00 pL. At +30, A held 6.10 pL and B held 16.05 pL. A lost **3.91 pL**, B gained **12.05 pL**, and the pair gained **8.14 pL**. At the three segmentation thresholds the combined gain was positive in every case (6.73–9.19 pL). B overtook A sometime after +5 and by +30. The exact minute falls between acquisitions. Both pockets could receive water while exchanging it, so these measurements alone cannot identify where the extra water entered or how much flowed through the junction. [Tracked pocket volumes and rates](../../../docs/blastocyst_e2_drainage_assessment.md)

## How the two pockets were coupled

We kept the earlier peeling model's aperture, adhesion, mobility and 50 Pa loading waveform. From movie minute +5, the load rises for one minute, holds for 23 and falls over the last minute. The model then continues through +65. A depletes as it sends water into the contact. B receives water leaving the contact and can also receive a constant external supply. Signed flux allows flow back into A after unloading. The pressure driving A scales with its remaining volume. B's excess pressure is its volume gain times an assumed stiffness. The primary stiffness gives B the same pressure change per pL as A at peak load (about 5 Pa/pL). These are physical scenarios for an event with unmeasured pressures. [Protocol](protocol.md) · [Coupled solver](../2026-12-03-junction-opening/simulate.py)

For inlet and outlet flows in pL/min, the balances are

$$
\frac{dV_A}{dt}=-Q_{\mathrm{in}},\qquad
\frac{dV_B}{dt}=Q_{\mathrm{out}}+S_B,\qquad
\frac{dV_{\mathrm{wall}}}{dt}=Q_{\mathrm{in}}-Q_{\mathrm{out}}.
$$

Here the wall term is the change in water stored in the opening contact. Adding the three rates gives the pair's external water supply. With zero external supply and an initially relaxed contact, widening the drainage path alone cannot supply the positive change in total pocket volume. The measured pre-event pair growth, 0.176 pL/min, also supplied too little for the central event estimate of 0.325 pL/min. Assigning all this water to B isolates one possible route.

## What passed

The model rates below use the fine BDF grid and physical minutes. Positive values mean the pocket grew. Sustained means that B kept the lead through +65.

| Preparation | A, +5 to +30 (pL/min) | B, +5 to +30 (pL/min) | First B lead (movie minute) | A, +30 to +60 (pL/min) | B, +30 to +60 (pL/min) |
|---|---:|---:|---|---:|---:|
| Movie, primary threshold | −0.157 | +0.482 | After +5, by +30 | −0.108 | +0.540 |
| Movie, three-threshold range | −0.182 to −0.125 | +0.394 to +0.549 | Same bracket | −0.123 to −0.066 | +0.446 to +0.604 |
| Peel, transfer only | −0.169 | +0.169 | +16.00, sustained | +0.015 | −0.015 |
| Peel, pre-event water supply to B | −0.122 | +0.298 | +13.11, A retook the lead near +64.3 | +0.152 | +0.024 |
| Peel, event water budget supplied to B | −0.073 | +0.399 | +11.79, A retook the lead near +54.7 | +0.284 | +0.041 |
| Peel, event budget and fitted B stiffness | −0.157 | +0.482 | +11.27, sustained | +0.132 | +0.193 |

For transfer alone, rigid and bonded walls drained A at only 0.005 and 0.019 pL/min, respectively, and B stayed smaller through +65. Peeling increased the flow enough for the pockets to exchange rank. B nevertheless reached only **8.23 pL at +30**, compared with **16.05 pL** measured. Changing how the movie was segmented moved the transfer-only crossover from +14.02 to +17.29 across the three initializations. All lay inside the observational bracket.

With the original receiver stiffness, adding water raised B's pressure. It opposed transfer while the donor was loaded and could drive water back into A after unloading. Reducing B's stiffness to one quarter let more water through. Under the event-budget supply, A then lost 0.186 pL/min and B gained 0.511 pL/min. A's loss was just beyond the 0.182 pL/min upper magnitude from the segmentations. None of the 13 fixed settings passed the joint event criteria at the primary threshold. None passed the subsequent-window criteria. A straight-line extrapolation of the pre-event rates also placed a crossover in the observed bracket (+23.19), despite missing both event rates. This limits how much the bracket alone can establish about the drainage mechanism.

![Measured and simulated pocket volumes and lead through movie minute 65](e2_pair.png)

The shaded interval is the gap in imaging that brackets the crossover. Points are measured volumes and bars span the three segmentations. In the right panel the bars come from computing B minus A at each threshold. A line above zero means B is larger. The dashed curve uses the event water budget and a fitted stiffness.

## What fitting one stiffness buys

After the initial stiffness comparisons, we used the measured net pair gain to set B's supply to **0.3254 pL/min** and fit its stiffness to A's +5 to +30 shrinkage rate. A stiffness of **0.4833 times the donor's peak stiffness** gave +30 volumes of **6.097 and 16.049 pL**. B overtook A at **+11.27 minutes** and remained larger. The two rates are linked by water balance once the pair gain and A's loss are used to set the parameters. Only the timing was excluded from this in-window calibration, and the movie cannot resolve the predicted minute. [Secondary fit protocol](stiffness_fit.md) · [Fit and numerical checks](fit_results.json)

The follow-up separates agreement during calibration from predictive performance. Over +30 to +60, e2 A continued draining and B grew still faster. With the same fitted parameters, the model sent water back into A. By +60 it gave **10.06 and 21.85 pL**, against **2.86 and 32.24 pL** in the movie. Over +60 to +65 it gave **+0.191/+0.134 pL/min** for A/B, against **−0.038/+0.564** measured. The prescribed pressure release and constant external supply fail together. This single movie does not determine the true pressure waveform, resistance, or how external supply was divided between pockets. The most discriminating measurement would be the pressure difference or flow direction after +30, when model and movie diverge.

## Numerical checks and reproduction

The main panel comprised 13 primary-threshold settings, each run at 96 and 192 radial volumes with BDF and at 192 with Radau, plus six alternative-threshold runs. All 26 refinement comparisons agreed on the classifications. The largest rate shift was 0.000135 pL/min and the largest sustained-crossover shift was 0.00431 minutes. The separate fitted comparison shifted the crossover by at most 0.00056 minutes. Across all 48 reported trajectories, the largest discrepancy in the water balance was below 0.00000011 pL. Reconstructing the volumes from the saved flux integrals and wall storage reproduced the rates and rank changes. The zero-receiver-pressure control reproduced the earlier finite-donor trace on its original 35-minute window. Two runs of the main panel produced identical trajectory files. All 71 blastocyst regression tests passed. [Main scores and qualification](results.json) · [Independent reconstruction and all rank changes](verification.json) · [Fitted trajectory checks](fit_verification.json)

Run the following in this study directory with the project Python environment. Set the output path to a new directory. The solver reads the archived finite-donor control for a numerical cross-check. Recorded times in the NPZ files are seconds since movie minute +5. The collector runs each setting afresh.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=/tmp/e2-junction-reproduction
python replay.py "$out" --workers 4
python fit_receiver.py "$out/fit"
python verify.py "$out"
python figure.py "$out" "$out/e2_pair.png"
```

[Full simulation trajectories on data4](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-e2-junction-pair-v1)
