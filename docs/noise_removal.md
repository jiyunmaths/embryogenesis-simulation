# Removal and recovery under intrinsic noise

Registered 12 November 2026 before any removal run under noise.
[Protocol](noise_removal_protocol.json). Runner: `embryo/noise_removal.py`.
Follows [noise-driven formation](noise_formation_assessment.md).

## Question

A noise-formed shared-pool population holds a limited N-dominant fraction. If
its N-dominant cells are removed, do surviving cells convert so that the count
returns toward the pre-removal fraction?

## Design

- **Preparation.** The 96 shared-pool populations of `noise-formation-v1` at
  system sizes 1,000 and 300, regenerated from the same seed to time 100 and
  required to match the saved states.
- **Branches at time 100, on the same noise per cell.** Untouched; every
  N-dominant cell removed; the same number of coactive cells removed (lowest
  index first); N-dominant cells removed with noise switched off afterwards.
- **Removal law.** Removed cells leave with their share of pool capacity, so
  ligand concentration is continuous. Survivor states are not changed.
- **Readouts at 200 and 300.** New N-dominant survivors; conversions of the same
  cells in the untouched branch; recovery ratio, defined as new N-dominant
  count over survivors times the pre-removal fraction.

## Registered decisions

- *Recruitment:* paired excess over the untouched branch above two standard errors.
- *Restoration:* mean recovery ratio at 300 of at least 0.8 is restored, 0.2 to
  0.8 partial, below 0.2 absent. Overshoot is counted separately.
- *Noise dependence:* conversions in the noise-off branch, with none expected.
- *Coactive removal:* whether existing N-dominant cells revert.

## Forecast, from the formation run only

Partial recovery at system size 1,000 and near-complete recovery at 300.

## Gates and limits

Preparation equal to the parent run within 1e-12; N-dominant fractions at the
two step sizes within 0.03. One run with no extension. The removal law, noise
law and system size are modelling choices; bands are not lineages.
