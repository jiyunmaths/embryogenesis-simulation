# Cell addition under intrinsic noise

Registered 12 November 2026 before any addition run.
[Protocol](noise_addition_protocol.json). Runner: `embryo/noise_addition.py`.
Follows [removal under noise](noise_removal_assessment.md).

## Question

Removal showed that a shortfall of N-dominant cells is corrected. When
N-dominant cells are added instead, do N-dominant cells revert, does host
recruitment stop, and do host cells turn G-dominant?

## Design

- **Preparation.** The 96 shared-pool populations of `noise-formation-v1` at
  system sizes 1,000, 300 and 100, regenerated to time 100 and required to match
  the saved states.
- **Branches at time 100.** Untouched; 4 or 8 N-dominant cells added; 4 or 8
  coactive cells added as the matched control. Host noise is identical in every
  branch.
- **Addition law.** Added cells are exact copies of cells of the same
  population (donors cycled, lowest index first). Each brings one unit of pool
  capacity, so ligand concentration is continuous, and then receives
  independent noise from a separate registered seed.
- **Readouts at 200 and 300.** Host cells newly N-dominant or newly G-dominant,
  against the untouched branch and against coactive addition at the same dose;
  reversions; fate of added cells; whole-population composition.

## Registered decisions

- *Trimming:* none if under 1% of original plus added N-dominant cells have left
  the band at 300.
- *Recruitment:* suppressed if host new-N minus untouched is below minus two
  standard errors.
- *G-ward response:* host new-G after N-dominant addition exceeds that after
  coactive addition at the same dose by more than two standard errors.

## Forecast

No reversion. Host recruitment suppressed at 1,000 and 300. Hosts turn
G-dominant at dose 8 for system sizes 300 and 100, little or not at all at
1,000 or dose 4.

## Gates and limits

Preparation equal to the parent run within 1e-12; band fractions at the two
step sizes within 0.03. One run with no extension. Copying cells is a declared
intervention, not a model of a chimera; bands are not lineages.
