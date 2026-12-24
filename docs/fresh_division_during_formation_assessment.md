# Profile formation during the 32-to-64-cell division wave

Moving the division wave 7.65 model time units earlier preserved
formation of N-high and G-high profiles under endogenous ligand in
all three fresh histories (1301–1303). Each history included the same
weak first-cleavage cue, its reverse and zero cue. Geometry, volumes
and contact conductances changed during the run. Mechanics evolved
independently of the marker concentrations.

The [registered protocol](fresh_division_during_formation_protocol.md)
used a 120³ grid and a mechanical timestep of 0.000234375. The
reproduced entry at $t=16.2$ matched the archived first 31 abscissions,
volumes, cue and marker states. The shifted wave yielded 32 more
abscissions between $t=17.4002$ and $20.5003$ in every history. All
runs reached 64 cells and the scheduled endpoint at $t=23.85$.

## Formation and persistence

All nine conditions met the registered formation criterion. Both
profiles appeared by $t=17.50$–$18.15$ and coexisted at every assessed
observation from onset through the endpoint. Nine or ten cells were
in cytokinesis at onset, with ten abscissions in the following model
time unit in each condition. The two profiles coexisted among the
new daughters from $t=17.70$–$18.45$ through the endpoint.

| History | Zero cue | Positive cue | Reversed cue |
|---|---:|---:|---:|
| 1301 | 32 / 32 / 0 | 28 / 36 / 0 | 30 / 32 / 2 |
| 1302 | 30 / 28 / 6 | 32 / 32 / 0 | 32 / 32 / 0 |
| 1303 | 30 / 33 / 1 | 28 / 36 / 0 | 28 / 36 / 0 |

Entries are N-high / G-high / intermediate daughter counts at $t=23.85$.
Of the 576 daughters across conditions, 561 held a resolved profile
throughout the final model time unit at the assessed observations.

Both daughters kept the mother's pre-birth profile at all assessed
chemistry steps in 156/156 resolved families (59 N-high and 97
G-high). Among 132 families whose mother was intermediate before
birth, both daughters entered the same resolved band by the endpoint
in 127 cases (76 both N-high and 51 both G-high). Four pairs were
still both intermediate. One pair had a G-high daughter and an
intermediate daughter. No pair ended in opposite resolved bands.

On the common time grid, coexistence began at the same observation
as the matched 32-cell late-wave control in six conditions and one
observation earlier (0.075 model time units) in three. In 286/288
matched families, both daughters had the label of their same-age
control cell at the same maternal lineage address, counting the
intermediate band. Both exceptions occurred in zero-cue conditions
(one each in histories 1302 and 1303).

## Numerical checks and scope

Independent amount-based chemistry replays on the recorded geometry
at timesteps 0.001875 and 0.0009375 agreed on family outcomes across
all nine conditions. Across the replays, 12 distinct online-versus-
replay labels differed at individual observations. Every pre-birth
maternal label and the final labels agreed. The largest difference
from the online run was 0.0964 on the log-concentration scale.
Mechanical timestep and grid were held at the original settings.

The comparison supports formation and daughter-profile persistence
during this division wave under native signaling. The three histories
are the independent units, with cue conditions and families nested
within them. Daughter retention was measured with signaling intact
in the same moving tissue. A separate intervention on the daughter's
environment or signaling is needed to assess how much of that
retention is cell-intrinsic. The one-way runs give a matched
comparison for a future marker-to-mechanics feedback experiment.

[Verified comparison data](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-division-during-formation-v1/comparison.json)
