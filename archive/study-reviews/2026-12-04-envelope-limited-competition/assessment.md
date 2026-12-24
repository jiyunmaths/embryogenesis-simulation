# Shared confinement can restore cavity dominance with pumps active

In the synthetic 12-pocket test, ongoing pumping with no shared confinement kept several pockets inflated. A stiff enough envelope reversed that outcome while the baths and pumps remained active. With pressure rising as soon as total water exceeded its starting value, an envelope stiffness of **30** gave a single dominant cavity in **12/12 seeds at both pump rates**. The total fluid ended just **3.3% above the starting inventory**, and its peak stayed below **4.2% above**. The stiffness is a model parameter without a physical calibration.

![Dominance at different envelope stiffnesses and with different allowances for free expansion](shared_confinement.png)

Left shows the number of seeds in which the same pocket held at least 80% of water by time 300 and over the last ten samples. Right shows the median and range across seeds of the largest pocket's final share, at the full pump multiplier. The dotted vertical line marks the predicted two-pocket turnover at about 7% above starting inventory.

## Opening space for multiple pockets

| Shared stiffness with no initial slack | Dominant at pump multiplier 0.1 | Dominant at pump multiplier 1 | Ending fluid at pump multiplier 1, relative to start |
|---:|---:|---:|---:|
| 0 | 0/12 | 0/12 | 7.74–11.60 |
| 3 | 0/12 | 0/12 | 1.402 |
| 10 | 0/12 | 0/12 | 1.125 |
| 20 | 6/12 | 10/12 | 1.048–1.062 |
| 30 | 12/12 | 12/12 | 1.033 |
| 100 | 12/12 | 12/12 | 1.010 |

Stiffnesses 3 and 10 left two wet pockets at both pump rates. At 30 and unit pumping, sustained dominance began at model times **8–129**. With an initial allowance of **5% extra water** before pressure built, stiffness 30 left two wet pockets and stiffness 100 gave dominance in **11/12** seeds. At **10% and 25%** free expansion both stiffnesses left two pockets sharing the water in every seed. Lowering the curvature ratio from 10 to 4 left three connected wet pockets even at stiffness 100.

## Why stiffness and free volume matter

Let $W$ be the sum of added pocket volumes. The pressure added from the envelope is

$$
p_E = K_E\max(0,W-W_{\rm free}).
$$

The pump-supported osmotic head was held at its previous value $p_*=0.4670$. Each membrane therefore sees the local pressure plus $p_E$. The common term cancels from pressure differences between pockets. The same pumps and solute leakage operate throughout, so the added pressure reduces water replenishment while the internal paths keep transferring water. This provides a finite-space constraint that acts across pockets.

For two equal wet survivors with volume $V$, the steady state balances $p(V)+p_E(2V)=p_*$. Let $V_m$ be the minimum of the local pressure curve. The wall response to an antisymmetric volume change depends on $p'(V)$ because the shared pressure is unchanged at fixed total volume. The two-pocket high-volume equilibrium becomes marginal when $V=V_m$. The required stiffness at that point is

$$
K_{E,2}=\frac{p_*-p(V_m)}{2V_m-W_{\rm free}},
$$

when the denominator is positive. In this model at curvature ratio 10, $2V_m$ equals **1.0704 times** the initial water. Stiffness **17.72** is the marginal value when pressure builds at the starting inventory. A **5% allowance** raises that estimate to **61.20**. With **10% allowance**, the equal pair can reach turnover before the confinement pressure starts acting. These are equilibrium thresholds. With twelve initially competing pockets, some runs at stiffness 20 still shared the water unequally at time 300.

## Pressure definition and limits

The main calculation retains the local pressure law chosen in the preceding synthetic studies. Flooring the local term at zero before adding envelope pressure cut off much of the curvature-driven decline in pressure. That control gave **0/12** dominant at both stiffnesses 30 and 100 and retained **5–7** wet pockets. The alternative is to floor the total pressure relative to bath after adding the envelope contribution. In the separately registered auxiliary comparison, flooring that total preserved dominance in **11/12** seeds at stiffness 20 and **12/12** at stiffness 30 with unit pumping. At stiffness 30 the dominance times were **14–199**. The two checks affect different terms. The total-pressure floor lets locally low pressure continue to drive redistribution whenever the positive common load is large enough. Independent solver comparison of one seed at each tested stiffness agreed on dominance and the number of wet pockets. [Total-pressure protocol](total_pressure_protocol.md) · [Auxiliary results](total_pressure.json)

The water and osmolyte budgets closed to within 2.9 × 10⁻⁹ and 4.2 × 10⁻⁹, respectively, across the 313 main trajectories. The exact-symmetry control stayed equal and all 24 zero-stiffness cases reproduced the previous bath-on controls. Three independently integrated DOP853 cases and three tighter LSODA cases agreed on dominance, wet-pocket count and onset sample. The largest final share or volume difference was 2.1 × 10⁻⁹. The checks also reproduced 60 equal-pair equilibrium roots. The analytical pressure balance and the synthetic runs use fixed, prescribed pocket positions and local links. They provide a mechanism linking the water available to multiple growing pockets to the conditions for a single winner. They supply neither an embryo stiffness measurement nor a proof of physical containment in a changing 3D tissue. All runs used model inputs without images.

[Registered design](protocol.md) · [All main readouts](scores.csv) · [Analytical thresholds and outcomes](results.json) · [Numerical verification](verification_independent.json)

Run `python run.py`, `python verify.py`, `python total_pressure.py` and `python figure.py` in the project scientific Python environment with one OpenBLAS thread per worker.
