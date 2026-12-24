# Does sustained pressure keep e2 pocket A draining after minute 30?

**Restoring the original donor drive produced only a brief return to drainage. Even holding A at an actual 50 Pa produced too little net loss over 30 minutes.** At the higher water supply, the 50 Pa arm brought B's growth just inside the measured range. It also raised B's pressure, so fluid began returning to A near movie minute +46. None of the six settings reproduced both pocket rates. This is one previously studied embryo. [Comparison protocol](protocol.md)

## Tests from the same state

At movie +30 the previous fit contained **6.097 pL in A and 16.049 pL in B**. A's imposed inlet pressure had just reached zero and the modeled pressure in B was **29.08 Pa** above its initial reference. The old archive saved volumes and transfers. To recover the complete junction, we reran the original prefix once for each grid and solver. The recovered volume traces agreed exactly with their archives. Each branch then received an identical copy of the radial pressures, front position, and integrated inlet and outlet volumes for its numerical setting. Holding the old supply and leaving A unloaded reproduced the full prior continuation exactly. [State and trajectory records](results.json)

The original nominal load multiplies A's remaining volume fraction. Restoring its 50 Pa setting over one minute therefore returned A to about 30.7 Pa at +31. A separate intervention ramped the actual donor pressure to 50 Pa over that same minute and held it there. A had finite water and received no external supply in any arm. B's supply was either the previous 0.3254 pL/min or 0.4320 pL/min, the observed combined gain of A and B at +30 to +60. Both continued unchanged through +65. The higher supply uses the outcome as an input. No mechanical parameters were refitted.

| Donor pressure | B supply (pL/min) | A rate (pL/min) | B rate (pL/min) | Minutes A drained in the 30-min window |
|---|---:|---:|---:|---:|
| **Movie** | Unmeasured | **−0.108** | **+0.540** | Unknown between acquisition bursts |
| Released | 0.325 | +0.132 | +0.193 | 0 |
| Released | 0.432 | +0.159 | +0.273 | 0 |
| Original drive restored | 0.325 | +0.059 | +0.266 | 1.25 |
| Original drive restored | 0.432 | +0.083 | +0.349 | 0.73 |
| A held at 50 Pa | 0.325 | −0.058 | +0.383 | 19.27 |
| A held at 50 Pa | 0.432 | −0.020 | +0.452 | 15.38 |

Rates are signed mean volume changes over +30 to +60 on the 192-volume BDF run. The experimental ranges across the three matched segmentation thresholds were −0.123 to −0.066 pL/min for A and +0.446 to +0.604 pL/min for B. Only the final arm met B's range. B remained larger throughout all six branches. [Observations and scores](results.json)

**Water entry and its distribution pose separate questions.** The measured total gain increased at all three segmentation thresholds. At the primary threshold the later interval requires about **3.20 pL more water over 30 minutes** than continuing the early supply would give, assuming negligible change in wall storage. The volumes alone cannot tell where that water entered. Routing it all to B brought B's growth closer to the observed value. At fixed 50 Pa, it also reduced net delivery from A's contact from 1.73 to 0.59 pL. By +60 B's pressure was 56.82 Pa at the early supply and 61.80 Pa at the higher supply, above the 50 Pa in A. With the higher supply the model ended at **5.50 and 29.60 pL** against **2.86 and 32.24 pL** measured. The correct combined gain leaves too much water in A.

![Signed pocket rates and receiving pressure for the matched continuations](pressure_supply.png)

In the left panel each open marker uses the earlier supply and its filled partner the higher supply. The cross marks the primary movie measurement. The rectangle spans the two individual rate ranges. The right panel shows the pressures that cause the 50 Pa branches to reverse.

## Five-minute burst challenge

The observed A slopes over +60 to +62.5 and +62.5 to +65 were **+0.053 then −0.226 pL/min**. B accelerated from **+0.490 to +0.683 pL/min**. The direction of each change held at all three thresholds. All six modeled branches had positive A slopes in both halves and slower B growth in the second half. For example, with A held at 50 Pa and the higher supply, the A slopes were +0.167 and +0.188, and the B slopes +0.265 and +0.244. All slopes use the same ten-second sampling and 16-point least-squares fit in each half. This same-embryo challenge shows where a constant source and pressure fail to reproduce the short-time behavior. [Final-burst data and method](../../../docs/blastocyst_e2_final_burst_assessment.md)

## Independent evidence of flow and pressure

- **e2 itself.** The three relevant deposited light-sheet acquisitions each have one fluorescence channel, 41 optical planes and 31 stacks sampled every ten seconds within a five-minute burst. The study describes structural fluorescence in the full-volume light-sheet protocol. Neither the acquisition metadata nor the paired volume tracks inspected here supply an A-to-B tracer or synchronized readings of the two pocket pressures. A's volume loss alone does not identify the destination of its water. [Schliffka public archive](https://doi.org/10.6019/S-BIAD1193) · [Acquisition checks](public_evidence.json)
- **Tracer in a different preparation.** Schliffka and colleagues' Supplementary Video 3 follows fluorescent extracellular dextran and cell membranes in a single optical plane. We retrieved the 61-frame movie and inspected frames across its five-minute biological interval. The authors identify filling and emptying of inverse blebs into the microlumen network. This supports a local mechanism for directing fluid. The recording supplies neither the e2 A–B connection nor a signed volumetric flux for that connection. [Paper and video description](https://www.nature.com/articles/s41556-024-01501-z) · [Tracer movie](https://static-content.springer.com/esm/art%3A10.1038%2Fs41556-024-01501-z/MediaObjects/41556_2024_1501_MOESM6_ESM.avi)
- **Pressure measured with a probe.** Chan and colleagues provide two representative blastocoel probe traces, each sampled for 30 seconds at 100 Hz. In the same descriptive 15–20 s window, the median readings were **1.03 and 1.98 kPa**. The corresponding first-five-second medians were −9 and −20 Pa. These are two individual examples, and the choice of time window affects the summary after penetration. The reference is the exterior. A pressurized blastocoel can have either sign of pressure difference between two neighboring pockets. These measurements establish a pressure scale for the probed cavities and leave the e2 pressure difference unresolved. [Chan et al., Extended Data Fig. 2](https://www.nature.com/articles/s41586-019-1309-x#Fig7) · [Original pressure workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1309-x/MediaObjects/41586_2019_1309_MOESM20_ESM.xlsx)

## Verification and reproduction

All 18 continuations completed with positive inventories. Twelve comparisons across grid and integration method agreed on rate signs and the rate-band decisions. The largest mean-rate or half-burst slope change was 0.000117 pL/min. The maximum water-balance residual was 0.000000105 pL. Independent reconstruction from contact storage and transferred water agreed with the saved volumes within 1.5 × 10⁻¹⁴ pL. Integrating the one-second boundary fluxes independently recovered each interval's signed transfers within 0.000046 pL. All 72 blastocyst regression tests passed. [Numerical record](results.json) · [Reconstruction](verification.json)

Run `study.py OUTPUT` with single-threaded BLAS, then `figure.py OUTPUT pressure_supply.png`. To reproduce the evidence check, run `public_evidence.py PUBLIC_DIRECTORY` with the archived study catalog, tracer AVI and Extended Data Figure 2 workbook. The script reads the original e2 OME metadata on data4. [Full trajectories, checkpoints and public inputs](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-e2-pressure-supply-v1)
