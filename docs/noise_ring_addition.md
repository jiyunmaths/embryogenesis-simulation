# Does N-dominant contact cause reversion on the ring?

Registered 12 November 2026 by Claude (Fable 5.2) at the user's request, before
any insertion run. [Protocol](noise_ring_addition_protocol.json). Parent:
[ring removal](noise_ring_removal_assessment.md).

## Question

The ring removal study found, post hoc, that N-dominant cells left the
N-dominant band when closing the ring made two of them neighbours. This run
tests that prospectively with a different manipulation: one cell is inserted
into the ring.

## Preparation and branches

The 96 ring populations of `noise-formation-v1` at system sizes 300 and 100 are
regenerated to time 100 and must match the saved states bitwise. Three choices
are then made per population from the window-averaged bands:

- **Host:** the lowest-index N-dominant cell with no N-dominant neighbour.
- **Apart site:** the lowest-index edge whose two cells are both not
  N-dominant.
- **Coactive donor:** the lowest-index coactive cell.

Populations lacking any of the three are excluded (the parent run gives 93 and
95 eligible). Each population forks into five branches:

| Branch | Inserted cell | Where |
|---|---|---|
| Untouched | none | — |
| N beside N | copy of the host | between the host and its right neighbour |
| N apart | the same copy | at the apart site |
| Coactive beside N | copy of the coactive donor | between the host and its right neighbour |
| Coactive apart | copy of the coactive donor | at the apart site |

## Insertion rule

The inserted cell has unit ligand capacity and starts with its donor's state
and ligand. The edge it splits is replaced by two edges of conductance 0.0825.
Host cells keep the parent noise; the inserted cell draws independent noise
from a separate seed, the same in every branch.

## Readouts and decision

Bands use G and N averaged over the 10 time units before times 200 and 300.
The primary readout is **members lost**: the host not N-dominant plus the
inserted cell not N-dominant, per population, in the two N-insertion branches.

- **Reversion on contact** is supported if members lost beside minus members
  lost apart, paired by population, exceeds two standard errors at time 300.
- **Graph control:** host loss beside an inserted coactive cell is compared
  with the untouched host.
- **Compensation:** the change in host-population N-dominant count against
  untouched is reported for every branch.

Flanking cells, the fate of each lost member and the band of inserted coactive
cells are reported descriptively.

## Numerical gates

Fine step 0.0025 and coarse step 0.005 on the same Brownian path. The per-cell
loss fraction in the two N-insertion branches must agree within 0.05, the site
choice must be identical, and the preparation must match the parent within
1e-12. One run; no added level, horizon, branch or criterion after outcomes.

The forecast is in the protocol file.
