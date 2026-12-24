# Starting ERK separates three recovery regimes in the four donor combinations

At starting GATA6 0.724500 and fixed ligand 0.05790566688642863, increasing the **initial** active ERK level switched the settled outcome from NANOG dominance to persistent double positivity for both combinations with donor 1041’s lower receptor concentration. Both combinations with donor 1025’s higher receptor stayed double-positive over the full sampled recipient range, from 0.1871691728 to 0.1878000082 on fine formation inputs.

| Starting NANOG donor | Starting receptor donor | Highest tested ERK with lasting NANOG dominance | Lowest tested ERK with persistent double positivity |
|---|---|---:|---:|
| 1025 (lower NANOG) | 1025 (higher receptor) | None in range | 0.1871691728, the range minimum |
| 1025 (lower NANOG) | 1041 (lower receptor) | 0.18732985 | 0.18732986 |
| 1041 (higher NANOG) | 1025 (higher receptor) | None in range | 0.1871691728, the range minimum |
| 1041 (higher NANOG) | 1041 (lower receptor) | 0.18775230 | 0.18775231 |

![Four donor combinations across the observed range of starting active ERK](figures/starting_erk_donor_cross.png)

With the lower receptor, higher starting NANOG extended the ERK range permitting recovery by **0.00042245 model units**, comparing the first double-positive samples. This places the eight recipient histories into three observed groups. Recipient 1022 started below both switches and recovered with either starting NANOG when it received the lower receptor. Histories 1003, 1032, 1042 and 1044 started between the two switches and recovered only with both 1041 values. Histories 1008, 1028 and 1030 started above both switches and stayed double-positive in every combination. Nearby recipient values overlap in the figure. [Recipient controls](seven_recipient_donor_swaps_assessment.md) · [Every tested starting level and outcome](../archive/study-reviews/2026-11-26-starting-erk-donor-cross/outcomes.csv)

The sweep varied ERK only at time zero. GATA6, NANOG, receptor and ERK then evolved under the original kinetics. Persistent double positivity meant remaining in band at all 1112 hourly readings through simulated hour 1111 and passing the terminal drift criterion. Every sampled run settled into either persistent double positivity or lasting NANOG dominance. The 0.00000001-wide brackets measure resolution in this fixed circuit at this ligand and observation horizon. [Registered protocol](starting_erk_donor_cross_protocol.md)

Both fine-input solvers agreed on every hourly marker label at all 837 levels per arm. Four additional integrations at tighter tolerances reproduced the hourly labels on both sides of both switches. The coarser formation inputs gave the same two brackets and classifications at all 829 shared levels. On those inputs, one recipient started at ERK 0.1882604656, extending the upper range. All four arms stayed double-positive across the extra upper tail. Each panel reproduced the eight archived recipients’ hourly classifications for all four arms. [Numerical results](../archive/study-reviews/2026-11-26-starting-erk-donor-cross/assessment.json) · [Raw simulation manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/starting-erk-donor-cross-v1/run.json)
