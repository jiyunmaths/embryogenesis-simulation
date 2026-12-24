# Formation under paired random reception heterogeneity

This study addresses formation after a finite random cue, following the
[11 November review](../reviews/2026-11-11-claude-todays-updates-review.md).
The [protocol](random_formation_protocol.json) is fixed before the prospective
runs. No further maintenance, exchange or challenge extension is included.

## Fixed model and paired inputs

Use the existing De Mot four-variable G/N/R/E circuit and full ligand dynamics,
with all intracellular and secretion/loss coefficients unchanged. Sixteen
identical cells start at G=N=0, R=2.8, E=0.25 and F=0.066. Local transport has
unit-capacity pools on a ring with edge conductance 0.0825. Shared transport has
one evolving pool of total capacity 16. The shared pool is not quasi-steady.
This compares transport settings during formation, not spatial convergence.

Seeds 11001–11012 generate twelve prospective PCG64 standard-normal vectors.
The raw and mean-centered vectors are saved in the protocol. For each nominal
amplitude sigma in {0.01,0.02,0.025,0.03,0.05,0.10}, cell i reads

$$
S_i(t)=[1+\sigma(z_i-\overline z)]F_i(t),\quad 0\leq t<10.
$$

The same draw is used for every amplitude, transport and solver. No sample-SD
renormalization, clipping, seed selection or redraw is allowed. Every gain must
remain positive; otherwise execution stops. Record realized SD, extrema and
all gains. Gaussian sigma is not the largest perturbation and has no calibrated
biological interpretation. There is no imposed alternating group or target
proportion. The heterogeneity itself is an imposed finite-duration perturbation,
not a model of spontaneous biological noise.

At time 10 restore equal reception exactly, preserving every physical state and
cumulative production/loss budget. All ligand secretion, loss and exchange remain
dynamic until 100. One zero-cue control per transport/method avoids redundant
zero runs for identical seeds. Maximum step and observations are 0.25.

## Formation and full distributions

A population forms **sustained opposing contrast** if both invariant-bound-
normalized G/N ranges exceed 0.001 and centered G/N covariance is negative at
every observation in 80–100. Record the same quantities at cue withdrawal, but
do not equate transient contrast with persistent formation. This readout does
not require bimodality or assign biological identities.

Save all cell GNRE and ligand trajectories and endpoint values, not only ranges
or pooled means. Report disjoint descriptive activity regions: N-dominant
(N/B_N>=0.8, G/B_G<=0.1), G-dominant (G/B_G>=0.8, N/B_N<=0.1), coactive (both
normalized activities>=0.25), and other. These fixed regions summarize model
states, not measured fluorescence classes or validated fates. They neither
control dynamics nor determine the formation criterion. Report final counts,
late count ranges and each cell's late band stability. Never split a nearly
uniform population into fictitious groups at its own N-range midpoint.

For every amplitude/context give formed draws out of twelve, Wilson 95%
intervals, full per-seed distributions and descriptive fractions. Report paired
shared-only/local-only/both/neither counts and paired seed-level difference.
Draws are independent perturbation realizations, not independent experimental
embryos or developmental histories. Amplitudes/transports are paired, and cells
and methods are nested. Twelve draws provide broad exploratory uncertainty;
they do not establish population-wide rates or proportion regulation.

## Numerical checks and fixed budget

The parameterized runner is `embryo.formation_assay`. Use BDF (rtol=1e-11,
atol=1e-14) and Radau (rtol=1e-12, atol=1e-14) on every condition. The 288 random
and four zero trajectories each have two exact segments (0–10 and 10–100):
**292 trajectories, 584 segment integrations**, two single-thread CPU workers.
No additional prefix or root is used. The candidate matrix is not expanded if
some amplitudes fail to form.

Require exact source coefficients and saved cue vectors, physical boxes,
full-history ligand budgets, exact fork state/budgets, natural reception after
the cue, BDF/Radau path and positive-log agreement using existing limits,
matched cross-context gains, zero-cue uniformity and common uniform transport
references. Check formation and descriptive-band classifications across methods;
preserve disagreement as unresolved. An independent saved-array reader imports
no assay analysis and reconstructs gates, observations and seed summaries without
solving. It must not turn a scientific negative into a numerical failure.

The earlier infinitesimal receptor-seed negative and imposed alternating-cue
retention remain scoped to their original inputs. This study does not infer a
Turing instability from finite-amplitude responses, prove asymptotic attractors,
fit experiments, regulate embryo proportions or validate mechanics. Size and
composition-recovery studies require a separate decision after this matrix is
interpretable. Late/reserved experimental outcomes stay closed.

```bash
python -m embryo.formation_assay --protocol docs/random_formation_protocol.json --output /new/root --execute
```
