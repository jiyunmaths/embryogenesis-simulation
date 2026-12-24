# Does the GATA6-high response gain resistance to a NANOG-favoring pulse as it matures?

Registered on November 23, 2026, before solving the later challenges. Use the same 23 tagged cells from 13 histories, original ERK gains and successful no-pulse trajectories as in the [early challenge](progenitor_nanog_challenge_assessment.md). The two earlier outcomes are known. A one-unit block left every tag double-positive, and a five-unit block sent every tag to NANOG-high.

## Challenge stages

For each cell, start from the exact archived state at its earliest tested successful higher-ligand exposure, T. Follow the unpulsed cell from T on its **original GATA6-depletion ligand**, as in the matched no-pulse copy. Identify three intervention times.

1. **Early.** At T the cell is double-positive. Repeat the prior challenges as controls.
2. **First marker crossing.** On this successful switchback trajectory, locate the first positive crossing of min(GATA6 / 2.202 − 0.8, 0.1 − NANOG / 1.856). Locate this event separately with two solvers. Use the time on this trajectory rather than the entry time on sustained higher ligand.
3. **Settled.** Use the unpulsed state at absolute model time 2600 after checking that its markers, normalized rates and spans meet the prior settling criteria. This is a late standardized sampling time, not a claim that the cell first settled at 2600.

At each stage compare no pulse and complete blocks of new ERK activation lasting one or five model time units. Retain all four intracellular variables during onset and washout and restore the tag's original ERK gain. Continue the original ligand on its absolute depletion clock. Additionally replay each tag's early original-ligand waveform from T for the marker and settled starting states. This exposes all three stages to identical subsequent ligand at each elapsed time, to distinguish cell state from the age of the ligand signal.

## Outcomes and validation

Classify GATA6-high, NANOG-high, double-positive or other using the registered marker cutoffs. Score at release and after 600 model time units of restored signaling in both solvers, extending to 780 if needed. Use constant class, normalized maximum rate and span at most 1e-6 in two 100-unit windows ending 200 units apart. Record per cell whether its GATA6-high state was present at release and at settlement. Report paired changes across the three stages, including all shams, and agreement between chronological and common ligand replays. Do not presume that resistance increases with time.

Require the original source balance and physical checks, complete cell-ID matching, unpulsed developmental path agreement with archived states within 1e-6 normalized units, a first-entry time difference at most 1e-4, and states on opposite sides of the boundary immediately before and after entry. Because marker entry is exactly on a threshold, score the verified entering boundary as GATA6-high for the zero-duration control at that instant. Verify BDF/Radau agreement within 1e-6 along all sampled paths, equal release and settled classes, and physical bounds within 1e-9. Check early challenges against the previous cells' release and settled classes. Independently recount the saved endpoints, cell IDs and paired outcomes. The result describes resistance to the two specified pulses in selected simulated cells.
