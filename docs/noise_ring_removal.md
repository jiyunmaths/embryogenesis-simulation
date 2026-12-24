# Does removal trigger replacement on the local ring?

Registered 12 November 2026 by Claude (Fable 5.2) at the user's request, before
any ring removal run. [Protocol](noise_ring_removal_protocol.json). Parent
studies: [noise formation](noise_formation_assessment.md) and
[shared-pool removal](noise_removal_assessment.md).

## Question

The shared-pool removal study showed that removed N-dominant cells are
replaced. Every cell there reads the same ligand. On the local ring a cell
exchanges ligand only with its two neighbours. Two questions follow:

1. Do surviving cells still convert toward the pre-removal N-dominant fraction?
2. Do the conversions sit next to the removed cells?

## Preparation and branches

The 96 ring populations of `noise-formation-v1` at system sizes 300 and 100 are
regenerated to time 100 from the same seed and must match the saved states
bitwise. System size 1,000 is left out because only 2.1% of ring cells are
N-dominant there at time 100.

At time 100 each population forks into four branches on the same noise:

- **Untouched:** continue.
- **Remove N-dominant:** remove every cell that is N-dominant in the
  window-averaged bands.
- **Remove coactive:** remove the same number of coactive cells, lowest index
  first. Their positions are not matched to the N-dominant cells.
- **Remove N-dominant, noise off:** as the second branch with noise set to zero.

## Removal rule

Each cell has unit ligand capacity and its own ligand concentration. A removed
cell leaves with its ligand. The ring then closes: the nearest living cells on
either side of a gap become neighbours through one edge of conductance 0.0825.
Survivor states and ligand are unchanged at the removal instant. Exchange
between living cells conserves ligand.

## Readouts

All readouts use G and N averaged over the 10 time units before times 200 and
300, with the usual activity bands.

- New N-dominant survivors, the same cells in the untouched branch, and the
  recovery ratio (new count divided by survivors times the pre-removal
  fraction), as in the shared-pool study.
- New N-dominant survivors split by the number of removed immediate neighbours
  (0, 1 or 2) and by ring distance to the nearest removed cell.
- Adjacent N-dominant pairs before removal against random placement.
- New G-dominant survivors, and the coactive-control readouts.

The unit is a population. Main readouts use populations with at least one
N-dominant cell and at least four survivors. Coactive-control readouts use the
subset with a full coactive match (92 of 94 at system size 300 and 40 of 96 at
100 in the parent run).

## Decisions fixed in advance

- **Recruitment:** paired excess over the untouched branch above two standard
  errors.
- **Restoration:** mean recovery ratio at 300 of at least 0.8 is restored, 0.2
  to 0.8 partial, below 0.2 absent.
- **Locality:** among populations with both kinds of survivor, the fraction
  newly N-dominant among survivors with a removed neighbour exceeds the
  fraction among those without by more than two standard errors.

## Numerical gates

Fine step 0.0025 and coarse step 0.005 on the same Brownian path; the
N-dominant fractions must agree within 0.03. The preparation must match the
parent within 1e-12. One run; no added level, horizon, branch or criterion
after outcomes.

The forecast is in the protocol file.
