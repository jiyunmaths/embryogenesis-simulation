# Hydraulic competition amplifies small differences, but local connections leave three pockets

We initialized 12 equivalent fluid pockets at 0.69 embryo radii. They shared the same starting volume up to a small random perturbation. With the original pressure law, in which pressure rises as a pocket fills, hydraulic exchange erased the differences. Adding curvature made pressure fall with volume near the starting state and let larger pockets draw water from smaller ones. **The nearest-neighbor network still produced no dominant pocket.** In the stronger-curvature follow-up, it left three disconnected survivors. All-to-all exchange produced a single survivor in every seed at 10 or 16 times the onset threshold for the pressure instability.

![Leading water share and number of surviving pockets](competing_pockets.png)

Points show medians over 12 perturbation seeds. Colored bands show the seed ranges. The dashed horizontal line marks the 80% dominance criterion. The dotted vertical line marks the instability of equal starting volumes. The shaded high-curvature range is a post-sweep sensitivity.

## Why differences grow or decay

The previous radial-load experiment supplied the starting added volume $V_0=0.14469$, microscopic film $V_f=0.025$, and wall stiffness $\kappa=1.5$. The present comparison uses the pressure law

$$
p(V)=p_0+\kappa V+A\left[(V+V_f)^{-1/3}-(V_0+V_f)^{-1/3}\right].
$$

The inverse-radius term is a spherical Laplace pressure approximation. The offset keeps the starting pressure the same across the curvature sweep. The donor's mobile fraction, $V/(V+V_f)$, reduces outward flow as its added volume goes to zero. With equal initial concentrations, advective solute transport preserves the concentration in all pockets. Both total water and total solute are conserved. The tissue is fixed and external pumping is paused in this assay. Pressure-driven coarsening with more general membrane and bridge transport has been examined previously. [Le Verge-Serandour and Turlier, 2021](https://doi.org/10.1371/journal.pcbi.1009333)

For small deviations from equal volume the linear rate of a graph mode is the product of its Laplacian eigenvalue, the common mobility and the negative pressure slope. At $A_*=3\kappa(V_0+V_f)^{4/3}=0.42276$, the pressure slope at the start is zero. Below this value differences decay in the linearization. Above it they grow. At equality, finite deviations can still evolve through the nonlinear terms. The exact-uniform controls remained exactly uniform at every tested strength, and turning exchange off preserved the initial deviations.

Growth of a difference is the first hurdle. With several pockets still exchanging water, the survivors grow and enter a range where the positive elastic pressure slope can stabilize coexistence. For two equal survivors holding the same total fluid as the original 12, the curvature ratio at which that state loses linear stability is **9.16**. For three it is **5.43**. Local disconnection offers a second route to arrest. Two pockets can have different pressures without exchanging fluid after intermediate pockets dry out.

## Results across the two graphs

| Curvature ratio | Nearest-neighbor graph | All-pairs graph |
|---:|---|---|
| 0 | 12 equal pockets, largest share 8.3% | 12 equal pockets, largest share 8.3% |
| 1.1 | 9–10 wet pockets, largest share 10–11% | 10 wet pockets, largest share 10% |
| 4 | Three isolated wet pockets, largest share 40–46% | Three wet pockets sharing fluid equally |
| 6 | Three isolated wet pockets, largest share 40–46% | Two wet pockets sharing fluid equally |
| 10 | Three isolated wet pockets, largest share 40–46% | One wet pocket in 12/12 seeds |
| 16 | Three isolated wet pockets, largest share 39–46% | One wet pocket in 12/12 seeds |

No condition in the original 0–4 range reached 80%. Altering the initial fluctuations from 0.02% to 2% in the registered comparisons did not create a dominant cavity. At curvature ratios 10 and 16 on the all-pairs graph, the sustained 80% threshold was first reached at times **26–182** and **6–25**, respectively. The largest initial fluctuation won in all 12 seeds of each condition, with winners distributed across eight directions. The starting radius is given by the previous cavity example. This experiment tests selection among those candidate directions.

At high curvature the local graph lost its wet connections. All 36 high-curvature nearest-neighbor runs ended with three wet pockets and three wet components. In this setup, dry pockets can receive fluid from a higher-pressure neighbor, but no such inflow reconnected the surviving pockets over the tested interval. The all-pairs comparison permits water exchange even when all other pockets are dry. Equal initial total conductance per site was used in both graphs.

## Verification and scope

All 290 registered cases and 72 high-curvature runs completed. The linear prediction matched short small-perturbation runs to within $1.3\times10^{-7}$ of the perturbation norm. Independent BDF runs carrying explicit osmolyte amounts reproduced endpoint classifications, sample dominance times, and the leading shares to within $4\times10^{-8}$. The largest water or solute budget error in the registered sweep was about $3.2\times10^{-15}$, and energy increased between output samples by at most $3.7\times10^{-13}$ within the numerical tolerance. Relabeling the same graph left the trajectories unchanged after restoring their label order.

These results show a distinction between initiation of coarsening and its completion. A single off-center survivor occurred in this fixed-geometry, closed redistribution test under strong curvature and effectively long-range exchange. Curvature at those amplitudes and connections between dry sites have not been calibrated. The model omits ongoing pumping, moving walls, and bypass channels in the nearest-neighbor case.

[Registered test](protocol.md) · [Primary scores](scores.csv) · [Solver verification](verification.json) · [High-curvature follow-up](high_curvature_protocol.md) · [Follow-up results](high_curvature.json)

In the project scientific Python environment, run `python run.py`, `python verify.py`, `python high_curvature.py`, and `python figure.py`. The sources are synthetic model outputs. There are no image inputs.
