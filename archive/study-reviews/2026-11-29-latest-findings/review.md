# Review of the 26–29 November identity findings

Claude session, 29 November 2026, at the user's request ("review my latest findings").

**Scope:** the 18 assessments written from 26 November (13:05) to 29 November. They cover:
- the Part B screen and the zero-cue origin;
- cue mixing;
- persistence and pulse tests: single mother, sham ligand, sensing off, partial sham, granddaughter, and common input (memory, switch, continuous);
- single-mother washout;
- the fresh histories 1301–1303: spatial cue, zero-cue volume, G inhibition, and division during formation.

**Not reviewed:** the tension-feedback run, which is still running.

**What I checked:**
- protocol hashes against the run outputs;
- a one-cell recomputation of the circuit;
- the volume factorial table and the equilibria;
- the lineage direction in the fresh cue arms.

I did not rerun any simulation.

## Verdict

**The numbers I checked reproduce.** The interpretation should be tightened in three places:
1. Most of the memory and plasticity results are the one-cell bistable switch.
2. Matching volumes delays the split; it does not prevent it.
3. The weak-cue "bias" in 1301–1303 is a dose effect, not regulation.

## Provenance

- **15 of 17 studies tie their outputs to the current protocol by hash.** The protocol hash is either in `registration.json` or embedded in the result files.
- **Two studies record no hash:** `zygote-cue-mixing-v1` and `entry-cue-origin-v1`.
- **Several follow-ups were chosen after outcomes were seen,** and the assessments label them that way. These are:
  - the dose crossover;
  - the timing intervals;
  - the division control;
  - the interface-width change from 0.085 to 0.070, made after the numerical stop on granddaughter `1101010`. It raised contact conductances by 21%.

## Checks

**One-cell circuit.** I used fixed ligand S, dN/dt = α/(1+(SG/K²)²) − N and dG/dt = (S/(1+N²) − G)/τ_g, with α = 10, K = 0.9 and τ_g = 0.1. Script and output: `onecell_check.py` and `onecell_check.txt`.
- **Equilibria at S = 4.5:** (9.22135, 0.05231), a saddle at (4.79566, 0.18751), and (0.01598, 4.49885). These equal the values in `fresh-g-inhibition-v2/comparison.json`.
- **The bistable window is S ≈ 2.088 to 5.175.**
- **Halving G's effect on N leaves a single G-high equilibrium** at (0.0581, 4.4849). This also matches.
- **Pulse outcomes, from the one-cell model alone:**
  - 0.5-unit pulses at 2.0 and 5.8: the cell recovers.
  - 2.5-unit pulses at 8.0 and 0.25: the cell switches and stays switched.
  - 3-unit pulse at 8.0: the cell switches.

  These are exactly the common-input memory and switch outcomes. The brief pulses sit just outside the window, at 2.0 < 2.088 and 5.8 > 5.175, so the cell only drifts slowly past the lost state and recovers.

**Volume factorial.** The t = 24 counts in `fresh-zero-cue-volume-v2/comparison.json` equal the assessment's table in every arm.

**Fresh weak cue.** In each history one cue arm agrees with the "receiving lineage becomes N-high" rule at 24–26 of 32 addresses, and the other at only 10–14. The cue reversed 4, 6 and 4 cells. The doses inherited at first cleavage were 7.0e-6, 5.3e-6 and 5.1e-6.

## Readings that need tightening

1. **The memory and plasticity battery restates the one-cell switch.** That is eight studies: persistence, single-cell pulse, sham ligand, sensing off, partial sham, granddaughter, common-input memory/switch/continuous, and washout. A cell keeps its profile while the ligand it senses stays within 2.09–5.17. It switches after a pulse long enough outside that window.
   - **"Intracellular memory" means bistability here, not a separate mechanism.**
   - **The 45.6% partial-sham cutoff matches the lower fold** if the untreated ligand at the critical families is about 4.58: 2.088 / 0.456 ≈ 4.58. That is inside the reported native ranges of 4.1–5.0. I did not extract the per-family ligand to confirm it.
   - **The family spread of 42.8–45.6% would then map to local ligand 4.58–4.88.**
   - **Sensing off giving all-N-high is forced,** as the assessment already says.

   This is the same pattern as the 23 November review, where a one-cell map predicted every endpoint.

2. **Matching volumes delays the split; it does not prevent it.** In the matched arm the between-cell spread grew from 2.27e-7 at t = 24 to 3.94e-4 at t = 31.5, about one e-fold per time unit. The uniform state is unstable, so any asymmetry seeds the split, and the time to identity scales with the logarithm of the seed's size. Volume differences are sufficient because they are the largest asymmetry present, not because they are special. Consistent with this:
   - a cue of only 1e-6 on matched volumes switched 24 of 32 cells;
   - onset moved from about 18 to about 9 as the entry cue grew.

3. **The weak-cue "bias" in 1301–1303 is a dose effect, not regulation.** The inherited dose of 5–7e-6 falls between the entry-cue rungs:
   - 1e-6 changed at most 1 cell;
   - 1e-4 gave a clonal map.

   In 1301–1303 the intrinsic map wins at about 26 of 32 addresses. Larger cues were not tested there; the 1201–1203 ladder suggests they would make the map clonal again. The same mixed patch fully reversed Part B, at about 9e-6 and with no cycle jitter, so the intrinsic asymmetry from jitter is what the cue competes with. **The mosaic gap from entry-cue-v1 is still open.** This corrects my own 28 November summary, which called this result "the first sign of bias rather than fixed fates".

## What holds

- Profiles form and pass to both daughters under native signalling, including when the division wave runs during formation: 156/156 resolved families, and 286/288 matched to the late-wave control.
- N-high is the default and G-high needs ongoing signal. This agrees with the mouse result that blocking FGF/ERK gives all-epiblast embryos, though it follows directly from the equations.
- The volume factorial shows that dilution, ligand production and ligand uptake can each seed the split. Production and uptake push the assignments in opposite directions.

## Open

- **Composition stays near 16:16 in every case.** Nothing has yet tested whether the circuit can give unequal proportions.
- **Each result rests on 1–3 deterministic histories** with one-way coupling from mechanics to chemistry.
- **A test that would separate regulation from bistability:** one in which cells' fate depends on their neighbours' fate rather than on the ligand window alone.
