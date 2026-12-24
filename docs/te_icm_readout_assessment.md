# TE/ICM marker readout on the frozen reference

The polarity readout reproduced an outside bias in mean nuclear-YAP and CDX2 scores by the 32-cell stage. It missed low nuclear YAP in exposed 16-cell-stage cells and did not separate late 32-cell inside and outside cells by the declared CDX2 cutoff. The same conclusions held at both timesteps in histories 1311–1315.

## When the scores diverged

| Comparison | dt = 0.125 | dt = 0.0625 |
| --- | ---: | ---: |
| Late 8-cell CDX2-high, all outside | 0/40 | 0/40 |
| Late 16-cell CDX2-high, all outside | 80/80 | 80/80 |
| Histories with any YAP-low outside cell during the exact 16-cell stage | 0/5 | 0/5 |
| Late 32-cell outside YAP-high | 145/145 | 143/143 |
| Late 32-cell inside YAP-high | 9/15 | 11/17 |
| Late 32-cell outside CDX2-high | 145/145 | 143/143 |
| Late 32-cell inside CDX2-high | 15/15 | 17/17 |

Counts use the registered score cutoff of 0.5 and pool cells descriptively across five paired histories. All cells at the exact 8- and 16-cell stages were outside. At 16 cells, the absence of low YAP among exposed cells held at cutoffs of 0.35, 0.5 and 0.65. CDX2 onset was threshold- and sampling-sensitive. At the first exact 16-cell sample, all 80 coarse-step cells and none of the 80 fine-step cells cleared 0.5. By the last sample none cleared 0.65 at either timestep. The late-8 count also changes from zero to all cells at 0.35. The protocol mentioned an undecided denominator, but the registered cutoffs define binary scores, so there is no separate undecided class in this assessment.

Hirate and colleagues found at least one exposed, apolar cell with low nuclear YAP in 14 of 25 control mouse embryos at the 16-cell stage. Posfai and colleagues detected CDX2 from early 16 cells and observed its gradual restriction to the outer lineage. The assay therefore supports a qualitative rise in CDX2 scores over the 8→16 interval and a later outside bias. It misses the early within-outside YAP distinction and leaves substantial overlap in the late 32-cell window. The readout response times were chosen for this pilot. Its scores have no fluorescence calibration and its developmental clock is compared by cell count only. [Hirate et al.](https://doi.org/10.1111/dgd.12235), [Posfai et al., Figure 1](https://elifesciences.org/articles/22906/figures#fig1), [Avdeeva et al.](https://doi.org/10.1242/dev.204717)

## What polarity added

At the final 32-cell snapshot every history had both groups. The mean outside-minus-inside difference was 0.274–0.519 for YAP and 0.075–0.195 for CDX2 across histories and timesteps. Binary exposure as the driver gave a larger mean difference for both scores in all ten paired comparisons. With that comparator, 0/15 coarse and 1/17 fine inside cells remained YAP-high, while 9/15 and 11/17 remained CDX2-high.

At each timestep, the polarity readout yielded three directly tracked internalization events with at least 0.25 time units inside. One crossed below the YAP cutoff after entry and two stayed high through the eligible observation window. The position comparator crossed after entry in all three, and neither readout crossed before or at entry.

The reference passes scalar polarity to both daughters. For a cell that stays exposed, the polarity law provides a positive production rate and no decay, so production drives it toward one. Low polarity can persist transiently after exposure changes, but the rule has no sustained low-polarity state for a continuously exposed daughter. This limits what a YAP filter driven by that scalar can reproduce. A direct test of the missing mechanism would compare asymmetric apical-domain inheritance against equal inheritance and score exposed low-YAP daughters before they internalize. Earlier inside-cell formation is a separate geometric check. Neither test was part of this pilot. [Reference polarity law](../benchmarks/blastocyst_dividing_zygote_cavitation.py#L227), [Reference division rule](../embryo/live_cavity.py#L855)

## Reference integrity

All ten registered runs completed through t = 9.5, just before the next division wave. Recorded snapshots for history 1311 matched the uninstrumented model exactly at both timesteps. The 76 overlapping snapshots in the coarse 1313 archive also matched by time, lineage address and NANOG/GATA6 label. All six registered source fingerprints matched after the run. The assay filtered saved polarity and position values and never fed either score back into the model. This was an early marker benchmark, so later restriction, lineage commitment and final TE/ICM proportions were outside the observation window.

[Locked protocol](te_icm_readout_protocol.md) · [Runner](../benchmarks/te_icm_readout.py)
