# Does an N-dominant cell revert when enclosed by N-dominant cells?

Registered 12 November 2026 by Claude (Fable 5.2) at the user's request, before
any enclosure run. [Protocol](noise_ring_enclosure_protocol.json). Parents:
[ring insertion](noise_ring_addition_assessment.md) and
[ring removal](noise_ring_removal_assessment.md).

## Question

The insertion study found a pair of N-dominant neighbours stable. Reanalysis
of the removal data suggested that reversion needs N-dominant cells on both
sides. That reading is post hoc. This run tests it directly.

## Preparation and branches

The 96 ring populations of `noise-formation-v1` at system sizes 300 and 100 are
regenerated to time 100 and must match the saved states bitwise. Host, apart
site and coactive donor are chosen as in the insertion study, once, from the
fine-step bands, and reused at the coarse step. Two cells are inserted per
population:

| Branch | Inserted cells | Where | N-dominant neighbours of the host |
|---|---|---|---:|
| Untouched | none | — | 0 |
| Enclosed | two copies of the host | one on each side of the host | 2 |
| One side | two copies of the host | one beside the host, one at the apart site | 1 |
| Coactive both sides | two copies of the coactive donor | one on each side of the host | 0 |

The enclosed and one-side branches add the same two cells with the same noise;
only the position of the second cell differs.

## Insertion rule

Each inserted cell has unit ligand capacity and starts with its donor's state
and ligand. Each split edge is replaced by two edges of conductance 0.0825.
Host cells keep the parent noise; inserted cells draw independent noise from a
separate seed.

## Readouts and decision

Bands use G and N averaged over the 10 time units before times 200 and 300.

- **Reversion when enclosed** is supported if the host is lost more often in
  the enclosed branch than in the one-side branch, paired by population, by
  more than two standard errors at time 300.
- **Which member:** the lost member of the run of three is reported. The post
  hoc reading predicts the middle one.
- **Graph control:** host loss with coactive cells on both sides.

## Numerical gates

Fine step 0.0025 and coarse step 0.005 on the same Brownian path, with the
fine-step sites. The fraction of hosts lost in the enclosed and one-side
branches must agree within 0.05, and the preparation must match the parent
within 1e-12. Band disagreements between step sizes at time 100 are reported,
not gated. One run; no added level, horizon, branch or criterion after
outcomes.

The forecast is in the protocol file.
