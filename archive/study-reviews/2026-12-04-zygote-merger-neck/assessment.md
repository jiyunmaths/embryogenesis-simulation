# A deformable neck widened the connection and still closed

Starting from the same t=16 fluid and solute state in history 1311, all three nominal arms formed the same enclosed connection around t=16.40. The original pressure-pooling rule kept the connection longest. With finite slit flow, allowing the walls to move almost tripled the duration compared with fixed contacts. The smaller lobe then drained and the neck closed. Neither finite-flow arm sustained the connection to t=30.

| Junction treatment | Last above the common opening threshold | Peak bottleneck area in embryo radii squared | Net slit transfer as % of initial embryo volume |
| --- | ---: | ---: | ---: |
| Instant pressure pooling | 17.815 | 7.40 × 10⁻⁵ | No finite slit flux in this arm |
| Finite slit, fixed walls | 16.518 | 1.93 × 10⁻⁵ | 1.64 × 10⁻⁶% |
| Finite slit, pressure-loaded walls | 16.778 | 1.95 × 10⁻⁴ | 1.61 × 10⁻³% |

All times are model time. The common opening threshold requires both pockets to remain above the wet cutoff, an aperture of at least 0.002 radii in width and 10⁻⁶ in area, and at least 0.01 radii of hull clearance. The original replay also reproduces all 29 archived half-unit water and topology observations from t=16 through t=30. Its original width-based aperture criterion remains positive slightly longer than the common area and wetness criterion.

## What closed the neck?

The original rule combines the pressure and preserves the two lobes' existing volume shares while they are pooled. Finite flow lets the volumes evolve separately. The smaller side had the higher pressure when the slit opened and sent water into the larger lobe. The default elastic mode opened the throat roughly ten times wider in area than the fixed-contact calculation. The same opening increased drainage through the slit. The smaller reservoir dropped below the wet cutoff near t=16.78, followed by loss of the cross-section itself.

The finite fixed-contact neck closed at essentially the same time when its storage was removed, or when mobility varied 100-fold from 0.1× to 10×. The softest wall case opened a still larger throat and transferred more water, yet lost the minimum donor volume earlier than the nominal moving-wall case. A larger opening can facilitate drainage without maintaining two wet reservoirs.

In the post-screen control, blocking the extra slit through-flow delayed loss of the qualified connection from t=16.78 to t=17.03 at both repeated resolutions. At t=16.78 the donor still held 0.00196% of initial embryo volume with slit flow blocked, compared with 0.00100% when slit flow was active. The remaining pathways and the growing neck still depleted the smaller reservoir. The blocked nominal arm eventually requested more neck water than the smaller lobe could provide under the symmetric storage allocation and stopped near t=24.45. The soft blocked arm lost its certified enclosure margin and reached the same storage limit near t=16.77. These are failures of the reduced diagnostic, and the record stops at the valid prefix. In the nominal moving-wall run the larger lobe itself shrank after the transfer and held about 0.055% of all added water at t=30. [Blocked-flow control](flow_block.md)

## Numerical checks

The original replay recovered the locked opening event and all 29 archived snapshots. Both finite nominal arms passed two additional timestep and two spatial refinement checks for peak area and net slit transfer. The largest of the final changes was 4.73% for the very small net flow in the fixed-wall arm. Water and solute budget residuals were below 7.2 × 10⁻¹⁵ and 9.0 × 10⁻¹³ in model units across all valid samples in the 41 runs. All four blocked-flow controls were censored at the storage limit. The constant-slit test matched the analytical thin-gap conductance and the positive-head flux changed sign under reversal. [Numerical verification](verification.json)

## What was calculated

The starting state and finite triple line come from the archived 64-cell geometry. The two lens mouths provide the local gaps on each side of the triple line. The solver combines thin-gap conductances in series across the two sides and in parallel along the line. A reduced elastic mode moves the zeros of the gaps in response to local fluid pressure. Neck volume is debited from the lobes as the neck fills. The pumps, envelope load, cell positions and ordinary contact-network exchange are identical across the main arms. The local elastic compliance, slit mobility and effective neck length are prescribed, uncalibrated model quantities. The nominal mobile gap reaches about 0.008 embryo radii relative to an assumed path length of 0.02 radii. The wider blocked-flow geometry exceeds that length. Thin-gap rates in these regimes have substantially more model uncertainty than the numerical checks indicate. Only one history and one junction are tested, with the rest of the embryo held fixed.

[Protocol](protocol.md) · [Supplemental refinement](refinement.md) · [Replay figure](neck_replay.png) · [Numerical verification](verification.json)
