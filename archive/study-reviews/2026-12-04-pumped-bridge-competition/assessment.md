# Continued fluid supply prevents dominance during competition and sustains an existing winner

With 12 nearly equal pockets, sustained supply throughout competition left several pockets sharing the water. The same supply, restored after one pocket already held the water, increased the winner's volume without reviving the drained pockets. This separates the conditions for **establishing** one cavity from the conditions for **expanding** it after it is established.

![Largest share and total added water with pumping on at different times](pumped_competition.png)

The curves show medians and ranges over 12 seeds. Curvature ratio is 10 and bridges retain their conductance after neighboring pockets drain. The 80% criterion and the starting water inventory are shown as dotted or dashed lines. Pump and membrane exchange rates scale together on the horizontal axis.

## Formation and maintenance results

| Supply switches | Dominant at time 300 | Final number of pockets above 0.02 | Largest share of added water | Final total added water |
|---|---:|---:|---:|---:|
| Closed competition | 12/12 | 1 | 100% | 1.736 |
| Supply active from the start, multiplier 0.03 | 0/12 | 3 | 33% | 9.70 |
| Supply active from the start, multiplier 0.10 | 0/12 | 3–4 | 25–33% | 10.07–13.43 |
| Supply active from the start, multiplier 0.30 | 0/12 | 3–5 | 20–33% | 10.07–16.79 |
| Supply active from the start, multiplier 1 | 0/12 | 4–6 | 17–25% | 13.43–20.15 |
| Supply restored after dominance, multiplier 0.10 or 1 | 12/12 at each setting | 1 | 100% | 3.36 |

No seeded supply-on formation run ever reached sustained 80% dominance, across **144** comparisons including weaker bridges, closing bridges, weaker curvature, and the pressure-floor alternatives. The same pocket won throughout all maintenance continuations. None of the drained pockets recovered an added volume above 0.02. The winner with supply restored grew to **1.93 times** its sealed volume.

The original pressure law can predict pressures below the external bath when a pocket begins growing. Flooring the pressure at bath pressure preserved the qualitative result. With unit exchange from the start, six to eight pockets remained. Restoring unit exchange after dominance still left one pocket in every seed. That check changes the transient head while keeping the equilibria at positive pressure.

## Mechanism

Each site pumps osmolyte at the same fixed rate. Water enters in response to osmotic pressure minus pocket pressure. Solute leaks toward the bath and travels with the internal hydraulic flows. At the initial symmetric volume $V_0$, choose the secretion rate so net solute and water exchange vanish. If $p_*=p(V_0)$, the bath-facing fluxes at wet sites are

$$
Q_i = \eta L_p\,[C_i-C_b-p(V_i)], \qquad
J_i = \eta P_s\,[p_*-(C_i-C_b)].
$$

Here $\eta$ is the common multiplier for exchange and pumping. The outward water mobility falls to zero as added volume approaches zero. An empty pocket can receive water if its pressure falls below the osmotic head. Local bridges still carry fluid past depleted sites.

A wet pocket gains volume once its pressure drops below the pump-supported osmotic head. With supply active early, multiple competitors move onto the large-volume branch of the pressure curve, where pressure rises with volume again and coexistence is stable to small exchanges. The isolated large-volume balance at curvature ratio 10 is **3.358**, matching the late volume per survivor at full supply. A drained pocket faces a large pressure to inflate under this law. Its pressure is **7.07** in model units, compared with the pump-supported equilibrium head **0.467**. Thus a single large pocket can expand while its dry competitors stay dry. Keeping the same pump everywhere still gives different outcomes depending on when it acts.

The linear calculation shows that small spatial differences can initially grow with both active and inactive supply. The bath also enables a spatially uniform inflation mode. At curvature ratio 10 and unit exchange the fastest spatial and uniform growth rates at the small-pocket state are 33.36 and 9.74 in inverse model time. These are initial growth rates. They do not predict the number of large pockets at the endpoint.

## Verification and scope

The model used 205 trajectories with explicit osmolyte amounts. Seven selected comparison cases agreed with both tighter DOP853 and BDF runs on the dominance score and survivor count. The early numerical Jacobian warnings in the BDF check did not change these readouts. Junction mixing reproduced the expected concentration in an independent two-inlet fixture. The sealed controls reproduced prior dominance times and leaders, and the exact equal-volume control stayed at its balanced state. In the first implementation, calculating the small membrane head by subtracting absolute concentrations and pressures produced a tiny common residual that the unstable uniform mode could amplify. The final runs compute deviations from the balanced reference directly.

The largest integrated budget error was **2.3 × 10⁻⁹** for water and **3.4 × 10⁻⁹** for solute. The model holds geometry fixed, gives each site an identical pump, and uses an external reservoir without a shared cap on water supply. In some formation runs the fluid inventory rose to more than ten times the starting volume. The volumes quantify the effect of replenishment in the model. Cell displacement, the geometry needed to contain those volumes, and the supply available in a real embryo remain outside the comparison.

[Registered design](protocol.md) · [Readouts](scores.csv) · [Time series and graph growth rates](results.json) · [DOP853 and mixing checks](verification.json) · [Additional BDF checks](verification_bdf.json)

Run `python run.py`, `python verify.py` and `python figure.py` in the project scientific Python environment with one OpenBLAS thread per worker. This test uses no image inputs.
