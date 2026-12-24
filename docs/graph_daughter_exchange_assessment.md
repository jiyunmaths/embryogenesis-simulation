# Donor-nearer profiles coexist with substantial plasticity

## Completed result — 11 November 2026

Both exchanged daughters remain **closer to their donor reference than to
their recipient-site reference** in the live and recipient-signal replay
branches. This result is consistent across all four numerical variants and
both orientations. It is a relative-nearness result, not preservation of an
unchanged profile: one replayed daughter moves substantially away from its
donor state. Surrounding cells and actual ligand pools also respond strongly.

The exposure check limits the interpretation further. The initial recipient
signals reinforce the donor G directions in this circuit. The assay therefore
does **not** demonstrate resistance to a genuinely opposing instructive cue or
autonomous cell identity, despite the opposite profiles of the new neighbors.

The [protocol](graph_daughter_exchange_protocol.json) and
[method](graph_daughter_exchange.md) preceded execution. All **32 continuations**
finished in **45.1 seconds** on two single-thread CPU workers: eight native
references followed by twenty-four dependent paths. No new prefix, division,
root search, fit, mechanics run, experimental-data scoring or independent
developmental history was added.

## Intervention and observation model

Reuse each variant's own accepted time-190 inherited-ring endpoint from the
[cleavage pilot](graph_cleavage_assessment.md). Swap the full G/N/R/E states
and ancestry of boundary daughters 1 and 2, leaving site ligand, capacities,
graph and total production/loss budgets unchanged. Their unswapped sisters
are 0 and 3. Immediately after the swap, each target's two neighbors carry the
opposite profile. Rotate the pair by two sites for the opposite source
orientation. This is one reciprocal pair, not two independent transplants.

All site capacities remain 0.5, total capacity 16 and edges 0.165. This is a
surgical intracellular-state transfer on a static graph, not physical migration
through a deforming tissue. Equal capacities preserve capacity-weighted activity
totals; these quantities are not measured molecular amounts. Continue time
190–280, assessed over 260–280, with unchanged intracellular kinetics.

Native and sham controls read their own evolving ligand. Crossed-live cells
also read their evolving recipient pools. In crossed replay, only the two
targets instead read the **native counterfactual recipient-site signal history**.
All actual ligand pools still receive secretion from current N and undergo
loss and conservative exchange. The replay cuts one feedback path; it neither
freezes the entire environment nor creates an independently evolving reservoir.
Actual and perceived signals are saved separately.

For each target, compute normalized four-variable RMS distances to the dynamic
native donor-origin profile (d_D) and recipient-site profile (d_R). Bounds are
G=2.202, N=1.856, R=5.6 and E=1. A margin d_R-d_D above 0.01 at every late
observation qualifies as donor-nearer; below -0.01 throughout is recipient-nearer;
otherwise the outcome is mixed/unresolved. No marker thresholds or fixed
cell-type labels are imposed. The native counterfactual describes what happened
without exchange, not a proven environmental attractor for the transplanted cell.

## Per-cell results

Tighter-Radau positive-orientation values at time 280:

| Branch | Daughter transfer | d_D | d_R | Late minimum margin | Outcome |
|---|---|---:|---:|---:|---|
| Live feedback | Origin 2 → site 1 | 0.00211 | 0.47394 | 0.47183 | Donor-nearer |
| Live feedback | Origin 1 → site 2 | 0.03660 | 0.50603 | 0.46944 | Donor-nearer |
| Recipient-signal replay | Origin 2 → site 1 | 0.00702 | 0.47654 | 0.46952 | Donor-nearer |
| Recipient-signal replay | Origin 1 → site 2 | **0.34894** | 0.79917 | 0.45023 | Donor-nearer, substantially changed |

All 32 target readouts across the sixteen crossed trajectories have the same
relative classification. These are nested numerical/orientation controls, not
32 independent biological observations. The replayed origin-1 profile remains
donor-nearer while being far from its donor reference. Thus relative nearness
alone cannot serve as an observation model for unchanged identity or exact
recovery. Absolute distances are essential.

![Daughter nearness, plasticity and perceived signal](images/graph-daughter-exchange.png)

Positive margins in the left panels coexist with substantial profile displacement
in the middle panels. Right panels separate dynamic actual ligand from the
perceived input. Green marks the registered assessment window. Native/sham
physical paths are bitwise identical.

## Signaling exposure and changing surroundings

At transfer, origin 2 enters a site with F lower than its donor input by
0.0131581; its direct ERK-rate change is -0.04522. Origin 1 enters a site with
F higher by 0.0131581; its direct ERK-rate change is +0.18771. F activates ERK,
which favors G and suppresses N in the source equations. These changes therefore
initially reinforce the low-G and high-G donor directions respectively. They
do not provide demonstrated instruction toward the opposite donor profile.

The environment also changes after transfer. Maximum normalized RMS response
among the thirty unexchanged cells, over the full trajectory, is **0.32480**
with live feedback and **0.32337** with target replay. This measures response,
not categorical switching or a late-window persistence claim for those cells.
The initial neighborhood validation does not imply neighbors remain unchanged.

| Branch / target | Final actual F | Final perceived S | Native recipient F |
|---|---:|---:|---:|
| Live / site 1 | 0.07418 | 0.07418 | 0.06463 |
| Live / site 2 | 0.06567 | 0.06567 | 0.07779 |
| Replay / site 1 | 0.07339 | 0.06463 | 0.06463 |
| Replay / site 2 | 0.06413 | 0.07779 | 0.07779 |

Live recipient pools adapt toward donor-like inputs. Replay prevents that
adaptation from changing the targets' perceived input, although the underlying
pools and neighbors remain responsive. The large origin-1 profile displacement
under replay shows that continuing signal history can alter the profile even
when the donor-nearer sign remains positive.

## Numerical qualification

All **146 targeted tests**, **496 numerical gates** and **2,340 independent
saved-array checks** pass. The independent reader uses an explicit cubic-Hermite
basis rather than importing the producer's spline/analysis, reconstructs all
gates and all per-cell distances/exposures, and integrates nothing further.

| Diagnostic | Maximum observed | Registered limit |
|---|---:|---:|
| Normalized physical-path discrepancy | 1.25e-8 | 1e-7 |
| Eligible positive-log discrepancy | 7.00e-8 | 1e-5 |
| Relative ligand budget residual, internal states | 8.62e-15 | 1e-9 |
| Relative ligand budget residual, sampled states | 8.41e-15 | 1e-9 |
| Native signal interpolation versus accepted internal states | 6.95e-12 | 1e-8 |
| Native/sham path discrepancy | 0, bitwise | 0 |
| Rotated-source path discrepancy | 3.43e-14 | 1e-7 |
| Capacity-weighted activity swap error | 3.55e-15 | 1e-12 |

Source mappings and ancestry are exact; ligand and budgets are unchanged at
exchange. No physical-box violations occur. Each late donor/recipient reference
pair remains well separated, and initial neighbors meet the registered opposite-
profile criterion. Replay changes only the selected intracellular input and
its Jacobian, leaving the amount/budget equations intact. All source artifacts
and producer files remain unchanged; the figure was inspected.

## What this resolves and the next decision

The transferred profiles remain relatively donor-like in changed neighbor
arrangements. Keeping the native recipient signal history does not reverse
that nearness, but does expose substantial intracellular plasticity in one
direction. Combined with the earlier cleavage/erasure controls, the evidence
supports persistent, primed regulatory profiles coupled to a responsive network.
It does not support unchanged autonomous identity, irreversible commitment or
resistance to an opposing instructive signal.

The next identity challenge needs an input verified to push each source profile
toward the opposite regulatory state, with a positive switching control before
withdrawal/recovery is interpreted. Do not select cue strength based only on
the recipient's native marker profile. This is a separate bounded design
decision, not permission for an automatic dose, horizon or transplantation
sweep. Empirical observation and physical-time mapping remain open, and no
3D movement, further division or fresh-zygote replication was tested here.

## Audit trail

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/graph-daughter-exchange-v1/`.
It contains pre-run registration/source snapshots; 32 trajectories with source
states, capacities, site and cell ancestry, perceived signals and budgets;
result/completion hashes; independent audit and auditor; inspected PNG/SVG and
figure source; assessment, verification and final artifact manifest.

Result SHA-256:
`995e7eeac7ca31d20cdb993347c0057d28e7a296e7059b090382a4032c60a1ad`.
