# Does the allocation of ERK gains matter for replenishment?

November 22, 2026. Fixed before evaluating new gain assignments. The adapted native result of 34 two-way successes among 68 eligible preparations was known. A timing check on a previously scored native path was used to choose the integrator.

## Design

Use all 72 adapted, 16-cell starts from the matched ERK study (24 parent noise histories repeated at three initial spreads). Copy physical cell states, shared ligand, indices and original 16 positive gains from the saved adapted BDF inputs. No relaxation before intervention. In separate copies remove the two lowest-index GATA6-high cells, remove the two lowest-index NANOG-high cells, or retain all cells as a sham. Keep the same assignment across the three operations. Tag the original double-positive cells before the gain switch.

- Native reference: identity permutation.
- Primary shuffle: permute all 16 gains uniformly without replacement.
- Survivor control: leave the cells designated for either depletion fixed and permute gains among all other cells. Both possible survivor gain multisets then exactly match native.
- Within-marker control: keep the same designated cells fixed and permute the other gains separately within initial NANOG-high, GATA6-high, coactive and other bands. Within-band continuous cell states may still differ.

Use 16 independently drawn permutations per shuffle family and preparation. Use NumPy default_rng with entropy [2026112207, spread, history, family number, draw], numbering the three families 1–3 and draws 0–15. Fixed points and repeated outcomes are allowed. Never resample based on success. Cells, draws and spreads from a history do not supply independent histories.

## Outcomes

Compare each treatment with the intact sham carrying the same gains. Retain the matched study's success rule: relative to sham, at least one net additional originally double-positive cell must enter the missing state, and no tagged cell may newly enter the opposite state. Require success after both depletions of the same preparation with the same assignment. Eligibility depends solely on the initial state. Report each direction, native and shuffled two-way rates, and the number of preparations whose outcome varies across assignments.

For each preparation take the fraction of its shuffles that succeed. Compare native minus this fraction using equal preparation weights; summarize separate spreads and a descriptive 95% interval by resampling 24 history IDs with replacement (4,000 draws, seed 20261122). Report the conditional Monte Carlo standard error from the within-preparation variance of the shuffle indicators. Interpret the original adapted assignment as one particular allocation. A difference in two-way frequency does not uniquely identify the causal cell or marker.

Secondary readouts are sham marker changes and the fraction of the original N/(N+G) displacement closed. Also report closure to the matched sham with the initial displacement as denominator. Average closure across shuffles within each preparation before taking medians across preparations; exclude undefined or zero initial gaps from closure. Keep population recovery distinct from tagged-cell replenishment.

## Numerical checks

Use the prior finite shared-ligand equations, production and loss integrals, vectorized published cell terms and the parent analytic Jacobian. Production integration uses LSODA (rtol 1e-11, atol 1e-13, maximum step 10). Save trajectories every five time units. Check native replays against every parent native variable-gain BDF trace through 600. Audit the first draw in each shuffle family for histories 0 and 1 at each spread, in all three operations, with the original Radau solver. Require maximum normalized path discrepancy ≤ 1e-6 and identical sampled endpoint classes. Check finite states, physical-bound slack and relative ligand-budget error ≤ 1e-9, and all starting states, gain multisets and indices exactly.

Follow each preparation through time 2,600. Test windows ending at 2,400 and 2,600 for constant marker classes, maximum normalized physical rate ≤ 1e-6 throughout the last 100 units, and normalized physical span ≤ 1e-6. If needed, advance **all assignments and controls in that preparation** in 200-unit blocks until two successive checks pass. Preserve time-2,600 scores as a common-horizon check. Report any numerical failures and the finite observation windows. No gain fitting, changes to starting chemistry or outcome-dependent selection of permutations.
