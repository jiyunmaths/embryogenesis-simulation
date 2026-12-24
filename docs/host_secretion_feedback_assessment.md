# Restored secretion changes the retained profile without erasing its G bias

Completed 13 November 2026. All **19 numerical gates and 382 independent
reconstruction checks pass**. Two-worker integration/summary took **254.41
seconds (4.2 minutes)**, followed by audit/rendering. All 32 focused preflight
tests passed. [Fixed method](host_secretion_feedback.md),
[protocol](host_secretion_feedback_protocol.json).

## What was changed

At t=200 transplant the parent early-only probe's complete G/N/R/E profile
into the noise-free reference tissue, preserving ligand, neighbors and contacts.
The two experimental branches start with exactly identical full states. Source
replay substitutes the simultaneously evolving native host's secretion q(N)
at the transplanted host. Feedback restoration uses that host's own N instead.
Every branch retains finite dynamic ligand, conservative exchange and evolving
neighbor chemistry. Native sham is the unmodified reference, not a matched
host-profile intervention. All future expression noise is zero.

The same 24 paired preparations, two topologies and two inherited noise-scale
labels are reused. Each timestep starts from its own qualified parent state.
There are zero new developmental histories. This is a prescribed state transfer
on a fixed graph; it is not natural formation, moving mechanics or division.

## Primary result: strict G dominance is lost; departure from N remains

At t=300, host counts in the original activity bands, enclosed context:

| Inherited scale | Branch | N dominant | G dominant | Coactive | Other |
|---|---|---:|---:|---:|---:|
| 300 | Native sham | 24 | 0 | 0 | 0 |
| 300 | Source replay | 7 | **17** | 0 | 0 |
| 300 | Feedback restored | 9 | **0** | 1 | **14** |
| 100 | Native sham | 24 | 0 | 0 | 0 |
| 100 | Source replay | 10 | **14** | 0 | 0 |
| 100 | Feedback restored | 10 | **0** | 0 | **14** |

Restored-minus-replay G-dominant fraction is **-0.7083 ± 0.0948 paired SE**
at scale 300 and **-0.5833 ± 0.1028** at 100. Both pass the fixed descriptive
effect rule (absolute mean ≥0.25 and greater than two paired SE). These are
signed paired summaries, not hypothesis-test p-values.

Outside-N fractions are 17/24 versus 15/24 at 300 and 14/24 versus 14/24 at 100.
Their paired differences, -0.0833 ± 0.0576 and zero, do not resolve under that
rule. Thus loss of strict G dominance is not wholesale recovery of N dominance.

All 14 enclosed hosts outside N in the original t=200 window remain outside
N at both 250 and 300 after restoration, classified as Other. Among the
initially G-dominant subset specifically (13 at scale 300, 12 at 100), every
restored host is Other at both readouts, whereas every replay host is G dominant.
No subset selection is used in the primary denominator of 24.

One-sided outcomes at scale 300 remain N dominant in every branch. At 100,
source replay retains one G-dominant host while restoration gives one coactive
host and 23 N-dominant hosts. These one-sided categorical contrasts do not
resolve. They must not be described as exactly zero response at both scales.

![Host secretion feedback](images/host-secretion-feedback.png)

Both timesteps give identical individual bands at both readouts. The gray
Other category is the complement of the original bands, not an inferred new
identity. Its continuous values below are essential to interpreting the figure.

## The continuous profiles prevent a misleading identity-erasure claim

Let g=G/B_G and n=N/B_N, using the original fixed activity bounds. G dominance
requires **g ≥0.8 and n ≤0.1**; coactivity requires both ≥0.25. Other includes
every remaining profile. These thresholds are unchanged.

For hosts initially G dominant, mean normalized G/N at the final window:

| Inherited scale | Native sham g / n | Source replay g / n | Feedback restored g / n |
|---|---|---|---|
| 300, 13 paired hosts | 0.0254 / 0.9602 | 0.9582 / 0.0150 | **0.7964 / 0.1127** |
| 100, 12 paired hosts | 0.0259 / 0.9595 | 0.9582 / 0.0150 | **0.7902 / 0.1193** |

Across these restored hosts, g ranges approximately 0.776–0.800 and n
0.109–0.135. They lie just beyond the strict G-band boundaries while remaining
strongly G biased and far from their native N-dominant counterparts. The
continuous change is real (roughly 0.16–0.17 lower g and 0.10 higher n), but the
categorical fall to zero G-dominant hosts amplifies its visual impact.

Therefore the defensible statement is **feedback changes the retained profile;
a graded G-high/N-low state remains**. Neither preservation of the original
strict profile nor erasure of all history dependence is supported. Native and
restored branches use the same fully coupled equations and graph, but start
with different host states and remain different over this finite interval.
They are candidates for coexisting network states, not yet certified stable
attractors or autonomous cell identities.

## Mechanistic interpretation: reduced own secretion, compensating neighbor supply

The model imposes production increasing with N. A G-biased, low-N host therefore
produces much less ligand than the native N-dominant source used for replay.
Restoration lets that source change alter its local signal and surrounding cells.
This source-law replacement is the only difference in the matched model arms.

Descriptive final-step rate diagnostics, averaged over the initially G-dominant
enclosed hosts (13/12), reconstructed from saved old_N, old_F and used_source:

| Quantity | Ω=300 replay → restored | Ω=100 replay → restored |
|---|---|---|
| Local ligand F | 0.10312 → **0.05452** | 0.10313 → **0.05419** |
| Host production q | 0.00953 → **1.84e-6** | 0.00950 → **2.37e-6** |
| Restored host ligand loss rate | 0.004498 | 0.004470 |
| Restored net neighbor inflow | **0.004496** | **0.004468** |

Neighbor inflow is g(F_left+F_right−2F_host), evaluated at the saved final
old-time state. It nearly balances degradation when the host's own production
is tiny. This supports a **network-supplied graded state**, rather than a host
maintaining its signal alone. These post-outcome instantaneous diagnostics are
not integrated flux budgets, registered additional effect gates, a neighbor
knockout or proof of biological necessity. Their small net ligand rate alone
does not certify equilibrium or stability of the entire chemical system.

## Qualification and limits

- Experimental starts, all ligand concentrations and contact maps match exactly;
  only the host source rule changes. No ligand reset or new noise draws.
- Native state/ligand replay and source-replay host state/window discrepancies
  are exactly zero. Source-replay ligand and nonhost environment match the
  native sham exactly throughout, as expected from the imposed equations.
- Both steps agree on every individual activity-band code and effect flag at
  250 and 300. Fraction differences are zero; maximum normalized mean G/N
  difference is **0.0004959**, below 0.05. This is endpoint qualification, not
  an exact-onset or full trajectory-error certificate.
- Maximum relative ligand-budget residual is **1.29e-12** and transport-sum
  residual **1.82e-17**, below their fixed 1e-10/1e-12 limits. The accounting
  includes the source actually used in each branch, including replay borrowing.
- The independent reader imports no producer analysis and reintegrates nothing.
  It reconstructs transplants, source laws, sampled final ligand updates,
  conservation, subsets, readouts, signed contrasts, gates and hashes. Unsaved
  extrema remain producer records, tested separately with manufactured cases.
- A read-only audit rerun passes all 382 checks. All **24 manifested files**
  and parent/live/snapshot source hashes match; no failure record. Figure
  inspected and copied unchanged into docs. Immutable verification retains its
  earlier false visual-review flag.

The 24 preparations are paired reused families, not additional histories for
each topology, scale, branch or timestep. Time, noise and activity units remain
uncalibrated. The host transplant is imposed; no biological lineage, natural
development, inheritance, proportion regulation, moving-contact or shape claim.
The source law itself has not been experimentally validated by this comparison.

## Next decision

Close this source-intervention matrix without a source-strength or duration
sweep. The next inexpensive question is whether the native and restored
endpoints are **distinct stable equilibria of the same coupled graph system**
or finite-time remnants. A steady-state residual/root calculation and full
chemistry–ligand Jacobian stability check would address that directly before
another long integration. Do not promote a threshold-defined Other category
into a new identity. No follow-up is launched by this assessment.

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/host-secretion-feedback-v1`.

- Result SHA-256: `f940d7f5586f1e2bcf677521dc4c77426c09e3e86ccd471cfeddd9bbfef719a2`.
- Independent audit SHA-256: `5f0b40af72ad9e4b606360de5a6070271e01a893993730a922c6065b4c8c08f3`.
- Sources: `benchmarks/stage_response/host_secretion_feedback*.py`.
- Tests: `tests/test_host_secretion_feedback.py` and the two preceding suites.

## Completed state-map follow-up

The [coupled state map](identity_state_map_assessment.md) now qualifies the
native/restored endpoints as nearby stable equilibria. Enclosed pairs remain
distinct in 15/24 and 14/24 conditions; the two timestep versions reach the
same roots. This strengthens the finite-window interpretation to local network
multistability, while leaving autonomy and developmental formation unresolved.
The source-intervention matrix is closed.
