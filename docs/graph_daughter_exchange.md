# Daughter-context exchange with a recipient-signal replay

## Fixed question

The [cleavage pilot](graph_cleavage_assessment.md) retained copied profiles but
did not test persistence in altered surroundings. This assay swaps full
intracellular G/N/R/E states and their ancestry between two daughters while
leaving ligand at the recipient sites. The [protocol](graph_daughter_exchange_protocol.json)
fixes the intervention, observation law, controls and numerical gates before
execution. This is a surgical state/ancestry transfer on a static graph,
not mechanical cell migration or experimentally calibrated transplantation.

Use each variant's own accepted 32-cell inherited-ring endpoint at time 190.
The positive orientation swaps adjacent boundary daughters 1 and 2 (zero-based).
Their unswapped sisters are 0 and 3. After exchange each target's two neighbors
have the opposite profile. For the rotated source orientation, shift the pair
by two sites, preserving the physical rotation test. There is one paired
intervention, not independent evidence from two transplanted cells.

All site capacities remain 0.5, total capacity 16, and ring edges 0.165. Ligand
amounts and cumulative production/loss budgets remain bitwise unchanged at
transfer. Equal capacities make the state swap conserve capacity-weighted
activity totals. These totals are not calibrated RNA/protein amounts. Full
ligand production, loss and conservative exchange continue, with fixed source
kinetics and no new division or external reception bias.

## Controls and actual signaling exposure

| Branch | Intracellular intervention | Signal read by targets |
|---|---|---|
| Native | None | Evolving site ligand |
| Sham | Copy selected states back to their own sites | Evolving site ligand |
| Crossed, live | Exchange target states and ancestry | Evolving recipient-site ligand |
| Crossed, replay | Same exchange | Native counterfactual recipient-site signal history |

Run native continuations first, then use their saved signal histories in replay.
Only the two targets have their perceived input overridden. All actual ligand
pools, including those at the targets, remain dynamic and receive secretion
from the current hybrid N states. The replay therefore cuts one feedback path
to the targets; it is not a closed independent fluid reservoir. Save actual
and perceived signals separately. No ligand amount is created by the input
override. Native/sham physical paths must agree bitwise.

Interpolate native F with a cubic Hermite curve using native observations every
0.25 and their analytic ligand-RHS slopes. Require agreement with all accepted
native internal states within 1e-8 normalized concentration and prohibit
extrapolation. No extra reference integration or root search is used.

**Opposite profile is not automatically opposite instruction.** In this source
circuit, F activates ERK, which favors G and suppresses N. Native N-high sites
have higher F. Consequently, moving a G-rich profile into such a site can
reinforce its G direction. Report the initial signal change relative to donor
input and its direct ERK-rate effect, rather than calling the manipulation an
instructive fate-reversal challenge. The native counterfactual is a reference
profile, not an experimentally measured environmental attractor.

## Per-cell observation model

At every time compare a target's normalized four-activity profile with the
**dynamic native** profiles at its donor-origin site and recipient site:

$$
d_D=\sqrt{\frac{1}{4}\sum_{k=1}^{4}
\left(\frac{x_k-x_{D,k}^{\rm native}}{B_k}\right)^2},
\qquad
d_R=\sqrt{\frac{1}{4}\sum_{k=1}^{4}
\left(\frac{x_k-x_{R,k}^{\rm native}}{B_k}\right)^2}.
$$

Here B contains the invariant upper bounds for G,N,R,E. The margin d_R-d_D is
positive when donor-nearer. Classify donor-nearer only when the margin exceeds
0.01 at every observation in time 260–280, recipient-nearer only when below
-0.01 throughout, otherwise mixed/unresolved. Report absolute endpoint and late
distances; relative nearness does not imply exact donor recovery or commitment.

Validate reference separation above 0.05 and initially opposing neighbor
profiles. Report actual/perceived input changes and responses in unexchanged
cells, rather than assuming the local context stays fixed after transplantation.
Native and sham are controls, not donor-versus-recipient classifications.

## Qualification and bounded execution

Execute **32 continuations**: four branches × two orientations × four solver
variants. Eight native paths precede twenty-four dependent paths. Two single-
thread CPU workers continue time 190–280, with 361 observations, step at most
0.25 and accepted internal states saved. No new prefix, division or cohort is
created. Manufactured tests cover permutation/ancestry, budgets and capacities,
the replay RHS/Jacobian, reference interpolation, native/sham identity and
profile-distance classification. Check physical bounds, cumulative ligand
balance against the original amount 16 times 0.066, source mapping, solver/log
agreement, rotation, replay inputs, counterfactual separation and sham equality.

An independent saved-array reader reconstructs gates, distances and exposures
without importing assay analysis or integrating again. Preserve failed gates
and ambiguous outcomes. No new dose, pair, exchange time, horizon or subsequent
division follows automatically. Donor-nearer profiles under reinforcing or
remodeled input do not establish autonomous identity or resistance to a truly
opposing instructive signal. Empirical observation/time calibration remains open.

```bash
python -m embryo.graph_daughter_exchange --execute --output /new/immutable/root
```
