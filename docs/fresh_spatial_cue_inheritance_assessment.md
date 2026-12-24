# Fresh zygotes form and inherit regulatory profiles with endogenous signaling

All three fresh histories produced both N-high and G-high profiles under
each cue condition, including zero cue. All 32 mothers per arm had resolved
profiles by the time they divided. Both daughters kept their mother's
profile through t = 31.5 in all 288 scored families across the nine arms.
The three developmental histories are the independent units. [Protocol](fresh_spatial_cue_inheritance_protocol.md) · [Complete counts and checks](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-spatial-cue-inheritance-v1/comparison.json)

| History | Zero cue at t = 24, N/G/intermediate | +x patch | −x patch | Direct N↔G reversals at t = 24 | Retained families per arm |
|---|---:|---:|---:|---:|---:|
| 1301 | 16/16/0 | 14/18/0 | 15/16/1 | 4/32 | 32/32 |
| 1302 | 16/14/2 | 16/16/0 | 16/16/0 | 6/32 | 32/32 |
| 1303 | 15/17/0 | 14/18/0 | 14/18/0 | 4/32 | 32/32 |

All cells were intermediate at the last initial cleavage. Both distinct
profiles first coexisted on the sampled stable portion of the 32-cell
stage between t = 17.475 and 18.15 across the nine arms. The first cleavage
transferred a signed imbalance of 5.05–7.03 × 10⁻⁶ of mean daughter N.
The direction of the weak patch changed some matched lineage outcomes,
and a split into both profiles occurred without any imposed patch.

One mother in the 1301 −x arm and two in the 1302 zero arm were
intermediate at t = 24. Their profiles resolved before their own births.
The mother-at-division tally was 137 N-high and 151 G-high across all arms.
All 288 families passed at birth, at the first observations at least one
and three model time units later, and at t = 31.5. Both independent CPU
chemistry steps found continuous retention in the same families, including
every completed chemistry step from daughter birth. Ligand sensing was
endogenous throughout. The final wave was scheduled after t = 24.

The CPU and GPU classifications agree at both formation anchors, all
maternal divisions and the final observation. The saved-geometry CPU
replays differ from the GPU at five transient cell observations, one in
1302 and four in 1303. The largest absolute log concentration discrepancy
is 0.096. The exact timing of those crossings remains unresolved. The
largest replay ligand budget residual is 1.30 × 10⁻¹³. A restart check in
1301 reproduced the next saved checkpoint observation exactly. Both
chemistry steps keep the same mechanical timestep and spatial grid.

The result establishes formation and one-generation inheritance in the
same fresh developmental histories. It leaves open which differences in
the zero-cue mechanics and transport seed the division of profiles,
whether the same behavior persists through division at the time of
profile formation, and how it changes with the regulatory feedback law.
