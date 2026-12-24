# First blastocyst tests

## Public movie feasibility

Use accession S-BIAD1193. Split the full-volume light-sheet data by acquisition session from the filenames, before examining pixels. September 2020 sessions are development data. Reserve the November 2020 session, including all of its embryos, unopened for later evaluation. Keep all chimeras outside this exercise. These are public, retrospective data. Verify specimen and channels from the source and distinguish study metadata from file-specific metadata.

For a worked control use the first September embryo in lexical order (200907_e4), the first available time stack in each half-hour burst. Do not substitute a more favorable embryo. Record relative time from the first acquisition, voxel spacing, z coverage, channel, and which quantities are measurable. Use the full 3D volume when an envelope and fluid boundary can actually be resolved. Otherwise annotate a fixed central optical slice in a common coordinate system and score visible cavity area only where its border is traceable. Do not promote a dark region to a lumen without membrane/context evidence. Mark absent, unresolved, cropped, and unlabelled separately. No population-rate estimate from this example. Report regions traceable on the development images as exploratory measurements with explicit QC. This exercise prepares the observation model and does not validate a detector on the reserved session.

Separate first visible cavity, dominance, and coarsening. For future biological dominance scoring lock a total-volume floor and detection uncertainty from controls in addition to largest-share and persistence. Coarsening requires two earlier resolved pockets and evidence of redistribution. A single detectable pocket cannot establish coarsening. Check scale and bath connectivity before reporting 3D offset. A missing ICM marker prevents a fate-labelled axis score.

## Hydraulic CPU verification

Use dimensionless spherical pockets with reference radius 1, surface tension 1, bath pressure 0, bath osmolar concentration 1, RT = 1, volume V = 4πR³/3, area A = 4πR² and excess pressure p = 2/R. There are two dynamic physical quantities per pocket, water volume V and solute amount n. Let c = n/V. A positive transmembrane inflow is A Lp (c − 1 − p). A pump adds solute at A j. A bath leak drains water at A k p and convects solute out at the draining concentration. A channel carries water from 1 to 2 at Q = g(p1 − p2) and solute at J = Q c_upstream + k_s(c1 − c2). Enter each channel flux once with opposite signs in the two balances. This minimal model assumes freely advected channel solute and a membrane impermeable to passive solute. It does not resolve channel-wall exchange, active blebs or fracture. Inflow and outflow must be accounted for separately.

Use fixed-step RK4 at Δt = 1/128 and 1/256. Stop at T = 6 or at the first time any pocket reaches half its own starting volume. Locate a crossing within a step by reintegrating the fractional step. Initialize two-pocket unequal cases with radius ratio 1.01 at conserved total starting volume and common concentration 3. Initialize symmetric and one-pocket cases at R = 1, c = 3. All coefficients not named in a case are zero.

| Case | Values and expected comparison |
|---|---|
| One-pocket equilibrium | Lp = 0.08, pump off. Pressure and osmotic jumps both equal 2. Verify pressure against the derivative of surface energy with respect to volume. |
| One-pocket pumping and leakage | Lp = 0.08, j = 0.025. Compare k = 0 with k = 0.02. Expect more retained water in the sealed pocket at a common time. |
| Two closed pockets | g = π, equal sizes, then unequal sizes in both label orders. Add a disconnected unequal pair (g = 0). Exact equal sizes stay equal. Only connected unequal pockets transfer fluid. |
| Small-perturbation rate | g = π, radius ratio 1.0001. Measure log growth in absolute volume difference from t = 0 to 0.5. The linear rate is gγ/(πR⁴) = 1. Independently integrate the separation-of-variables quadrature up to half the smaller starting volume for the 1% case. |
| Pump and bath both active | Lp = 0.08, j = 0.025, k_s = 0.1, compare g = π with g = 0.01π. Report the half-volume time or censoring and size contrast at a common time. Either slow or fast competition is an outcome. A finite observation without a crossing cannot establish permanent arrest. |

Verify label reversal, uniform and disconnected invariance to 1e-10 relative, linear rate, independent half-time, change in half-time and final volumes under step halving all to 1%. Require absolute total water and solute budget errors below 1e-6 of their initial totals at every sample. Check an independent numerical integral of exterior flux against physical totals as an additional diagnostic. Report all conditions, including failures. No biological time or parameter fit is inferred. [Hydro-osmotic coarsening theory](https://doi.org/10.1371/journal.pcbi.1009333)
