# A short initial ligand exposure was enough for G-high inheritance

Only the first 0.205–0.530 model time units of the early two-cell ligand
signal were needed at the earliest tested cutoffs that passed at both
chemistry steps. The remainder of each mother's trajectory and both
daughters' trajectories used the one-cell signal. Both daughters were
G-high at birth and at every checked chemistry step through t = 31.5.

| History and mother | Previous tested duration | Earliest duration passing both steps | Switch-back time | Share of early interval | Share of excess ligand exposure |
|---|---:|---:|---:|---:|---:|
| 1301, `11101` | 0.4175 | 0.4200 | 19.2450 | 15.1% | 21.9% |
| 1302, `10010` | 0.5275 | 0.5300 | 21.9800 | 24.6% | 38.3% |
| 1302, `01011` | 0.2025 | 0.2050 | 20.2300 | 7.3% | 10.1% |

Durations are measured from depletion. Excess exposure is the integrated
positive difference between the two- and one-cell ligand traces, divided
by the corresponding integral over the full early segment. The 0.5300
duration passed in all three families. The other families also passed
earlier. For mother `01011`, withdrawal at the earliest passing duration
came before the ligand excess reached its peak.

At the immediately preceding cutoff, both daughters in each family still
ended G-high, while both were born intermediate at the coarser step.
For `10010` alone, the finer step also passed at 0.5275. All other
tested timings agreed between steps. The pass–fail difference near these
cutoffs reflects whether G-high was already present at birth, given that
both daughters at the adjacent earlier cutoff reached G-high by t = 31.5.

We scanned 3,108 family-specific handoff times at each chemistry step.
Within each family and step, every tested cutoff after the first pass also
passed. Full tissue replays reproduced the reduced marker endpoint
amounts and the birth and sustained-profile scores at the tested cutoff
boundaries and controls. The largest ligand-budget residual was
8.61 × 10⁻¹⁴. The cutoff resolution is 0.0025 model time units on the
tested grid, with the one observed timestep disagreement reported above.

[Protocol](fresh_lineage_ligand_prefix_protocol.md) ·
[Per-family cutoff scans](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-lineage-ligand-prefix-v1/comparison.json)
