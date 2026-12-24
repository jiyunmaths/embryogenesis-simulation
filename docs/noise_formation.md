# Formation from intrinsic noise in identical cells

Registered 11 November 2026 before any stochastic circuit run.
[Protocol](noise_formation_protocol.json). Runner: `embryo/noise_formation.py`.

## Question

The random-cue, timing and removal studies show that the published circuit
turns an *imposed* reception difference into discrete states, cell by cell.
They do not test symmetry breaking in identical cells. This study asks two
things at the unchanged kinetics:

1. Does ongoing intrinsic expression noise alone produce discrete G/N activity
   states in 16 identical cells?
2. Does ligand communication change the resulting composition, compared with
   cells that cannot communicate?

## Design

- **Cells.** Sixteen identical cells from the registered uniform start. No
  reception gain, cue, removal, division or mechanics.
- **Noise.** G, N and R follow `dX = (p - d) dt + sqrt((p + d)/omega) dW`, where
  `p` is production and `d` first-order loss. ERK activity and ligand are
  deterministic. `omega` is a system-size scale with no calibration. Levels:
  none, 10,000, 3,000, 1,000, 300 and 100, fixed from order-of-magnitude
  reasoning only.
- **Contexts.** Shared pool, local ring, and a *clamped* control in which every
  cell reads the noise-free shared ligand path. Clamped cells are independent,
  so it is the reference for "no communication".
- **Pairing.** The same noise increments are used in every level, context and
  step size. The unit is a population; there are 96.
- **Integration.** Euler-Maruyama to time 300 with step 0.0025, and a paired
  run with step 0.005 on the same Brownian path.
- **Readouts.** G and N averaged over the ten time units before 100, 200 and
  300, classified with the existing activity bands.

## Registered decisions

- *Formation:* mean non-coactive fraction at 300 of at least 0.05 in a
  communicating context, with the noise-free row uniform.
- *Communication:* paired N-dominant count difference from the clamped control
  larger than two standard errors.
- *Regulation:* in addition, the bootstrap 95% interval of the N-count variance
  ratio (communicating over clamped) lies below one. Otherwise the result is
  reported as independent switching.
- *Drift:* change in N-dominant fraction from 100 to 300, and reversions.

## Gates

Noise-free rows uniform and equal between shared and clamped; noise-free
endpoint within 2e-3 of the registered BDF zero-cue endpoint; band fractions at
the two step sizes within 0.03; clipped updates counted. One run, no extension
after outcomes.

## Limits declared in advance

The noise law, the choice of noisy variables and `omega` are modelling choices.
Bands describe model activity, not measured lineages. Step-size agreement is
checked on distributions, not on individual switching paths.
