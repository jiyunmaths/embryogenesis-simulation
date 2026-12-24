# Does unequal water supply select a single cavity?

We tested whether pockets can reach different sizes by receiving different amounts of water from their neighboring cells. Each of seven archived 64-cell tissues was its own control. Pump assignments and conductance changed on the same starting contacts. The registered criterion for dominance was one pocket holding at least 80% of the water for three consecutive observations while the tissue retained at least half its starting water. Times 36 and 90 correspond to about four and ten hours under the existing e2 unit convention. This experiment concerns the distribution of water within the tissue. The outer tissue surface was fixed.

## Seven-history comparison

**None of the 280 main comparisons reached dominance by either deadline.** Across all four conductances, five inflow rules and two pump rates, the highest lead shares were 14.36% at four hours and 21.25% at ten hours. Both occurred in history 1304 with inner-enriched pumping, the lower pump coefficient and the highest conductance (0.03× reference). Even in that most favorable case, most of the water remained elsewhere. At the primary 0.003× conductance the highest ten-hour share in the main panel was 3.49%.

| Supply at the primary conductance | Pump coefficient | Water relative to start | Share in largest pocket | Pockets with ≥¼ of its volume | Fraction of leader’s gain transferred through contacts |
|---|---:|---:|---:|---:|---:|
| Uniform, pressure-limited | 1× | 5.65× | 1.54% | 100 | 45.6% |
| Variable by cell, pressure-limited | 1× | 6.31× | 2.31% | 80 | 29.0% |
| Uniform, pressure-limited | 13× | 14.50× | 0.35% | 327 | 8.2% |
| Variable by cell, pressure-limited | 13× | 14.96× | 1.70% | 97 | 17.2% |

Entries are ten-hour medians over seven histories, with the original random assignment for each variable-supply row. A high pump coefficient can fill many pockets before pressure differences have time to redistribute much water. Introducing a 30% spread in cell pump strength increases the leading share relative to its uniform counterpart. It still leaves many large competitors. At four hours every primary-conductance condition had at least 58 pockets at or above one quarter of the leader's volume. The deliberately unlimited 13× pump control produced 3,623–6,383 times the starting water by ten hours. These unbounded values are a control on the inflow law and cannot be interpreted as embryo expansion.

## Local supply, transport and position

Water entering through a pocket wall and water arriving through the contact network were accounted for separately. In 180 of the 210 main cases at or below the primary conductance, net transfer supplied less than 32% of the ten-hour leader's gain. It reached 47.05% in one case. The forecast that **every** such fraction would stay below 32% failed. In embryo e2 the 0.32 comparator comes from one pocket's net loss divided by another's net gain. The movie does not directly measure flux from one to the other.

The spatial sign check also failed. With outer cells enriched and the stronger pump, the leader lay farther from the center than the median contact in only 1/7 histories. With inner cells enriched, it lay closer in 7/7. Assigning higher pump strength to outer cells is insufficient to infer a peripheral winning site. Inner and outer enrichment change the mean strength as well as its distribution. The matched runs do not identify a position effect at constant total supply.

## Does the result depend on the random pump assignment?

At the primary conductance, each history supplied 16 additional assignments, paired across the two pump coefficients. At the stronger coefficient, **all 16 assignments in each of the seven histories** gave the same ordering result. The leading pocket was among the three most strongly supplied contacts, and it differed from the pocket that started largest (112/112). Its ten-hour share was only **1.15–3.02%**. The median fraction of its gain delivered through contacts was 18.6%. At the lower coefficient, the leader was among the top three strengths in 94/112 assignments and differed from the initial leader in 111/112. No repeat reached dominance by either time.

Across the full 504 paired comparisons, 0/7 histories produced a sustained dominant pocket under any tested condition. All simulations gained water by ten hours. In the registered panel at the primary conductance, variable supply increased the ten-hour leading share and changed the winning contact relative to pressure-limited uniform supply in all seven histories at each pump coefficient. The additional draws are repeat assignments within those same seven histories.

![Water growth and the share in the leading pocket at ten hours for five supply rules. Lines show medians and shading gives the range across histories.](inflow_selection.png)

## Verification and limits

All 504 cases passed both BDF tolerance checks, including agreement on the leader and dominance at both endpoints. The largest absolute discrepancy in leading share was 0.0000072 and the worst relative whole-water budget error was below 1.4 × 10⁻¹¹. All 14 historical reduction comparisons passed. A direct channel-pressure solve reproduced the registered heterogeneous case within 1.2 × 10⁻⁸ of initial total water in each pocket's volume. The reconstructed endpoint budgets, separate rescore of all nine forecasts, and all six supplemental LSODA readouts agreed. Seven of the nine forecasts were supported (mean Brier score 0.196). All 45 relevant unit tests passed. SciPy emitted an internal BDF difference-update warning. All returned trajectories were finite and passed the registered numerical checks. The forecasts concern simulator behavior. These scores are not prospective validation against a movie.

There is no local source measurement for these seven tissues. The 30% variation, inner-to-outer contrast, pressure limit, conductance-to-pressure mapping and time conversion are assumptions. Pump coefficients were paired, but realized water supply can differ when strength and pressure change. Each cell can supply several pockets independently. The geometry excludes pocket-wall motion and physical merger.

**Next discriminating test.** Give pockets a physical volume-to-radius calibration and check whether neighboring pockets can meet on the observed timescale. Then compare conservative merger on contact with merger disabled, on the same geometries and with the same supply and exchange. Score the loss of separate pockets and the time to sustained 80% dominance. A merger criterion chosen to reproduce dominance would make that outcome uninformative.

[Registered protocol](../../../docs/blastocyst_inflow_selection_protocol.md) · [Method and reproduction commands](method.md) · [Tables by condition and history](tables.md) · [All readouts](readouts.csv) · [Numerical verification](verification.json) · [Simulation archive](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-inflow-selection-v1)
