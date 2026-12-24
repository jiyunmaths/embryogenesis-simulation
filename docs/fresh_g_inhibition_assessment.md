# Formation and inheritance depend on G inhibition of N

Halving the sensitivity of N production to G at the uniform zygote
state prevented both profiles from forming during the observed window
in histories 1301, 1302 and 1303. Under endogenous sensing, every cell
in all nine weakened developmental arms stayed intermediate at every
checked integration step through t = 31.5. N ranged from 4.167 to
4.238 across the weakened arms. The original circuit reproduced both
profiles at t = 24 and retained all 288 resolved maternal profiles in
both daughters. [Protocol](fresh_g_inhibition_protocol.md) · [Paired results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-g-inhibition-v2/comparison.json)

The intervention replaces G inside N production with
$0.5G+0.5G_*$, where $G_*=0.22412$ is the uniform zygote reference.
At that reference the two circuits produce N at the same rate. The
local production slope with respect to G is halved. Degradation, the
effect of N on G, and the finite extracellular ligand equations are
the same in the two arms. The recorded 3D motion and transfers are
shared.

## An established N-high profile is lost after late weakening

For the pulse assay, use the intact circuit's profiles at t = 24 and
compare intact versus weakened feedback at the common perceived
ligand of 4.5. The two pulses last 0.5 model time units. Ligand 5.8
opposes N-high and ligand 2.0 opposes G-high. Recovery requires the
mother and both daughters to have the original profile at the specified
milestones and the final daughter markers to lie within 0.05 log units
of the matched unpulsed controls.

| Circuit after t = 24 | Starting profile | Recovered after the opposing pulse and inherited in both daughters | Retained in matched unpulsed families |
|---|---|---:|---:|
| Intact | N-high | 136/136 | 136/136 |
| Intact | G-high | 149/149 | 149/149 |
| Weakened | N-high | 0/136 | 0/136 |
| Weakened | G-high | 149/149 | 149/149 |

The 136 N-high and 149 G-high families are repeated measurements across
the nine history-by-cue arms. Three intermediate mothers at t = 24
remain in the saved outputs. After late weakening, N-high mothers had
left their original band by division even without a pulse. Every
N-origin daughter was intermediate at t = 31.5 in the pulsed and
unpulsed arms. G-high mothers and both daughters recovered the profile
after the opposing pulse. When the circuit had been weakened from the
zygote, the common ligand of 4.5 drove the initially intermediate
preparations to G-high by the final readout.

At fixed volume and ligand 4.5, the intact circuit has two stable
equilibria and an intervening saddle. The weakened circuit has only
one equilibrium, which is stable and G-high. This explains the loss of
stable N-high at that input and why G-high recovery can persist after
the loss of bistability. The intermediate N-origin endpoints are
finite-time responses. The endogenous formation conclusion also applies
to the observed developmental window.

Both chemistry steps reproduced the archived intact endpoints and
agreed on the scored formation, recovery and inheritance labels. The
largest ligand-budget residual was 1.38 × 10⁻¹³.
[Replay code](../benchmarks/stage_response/fresh_g_inhibition.py)
