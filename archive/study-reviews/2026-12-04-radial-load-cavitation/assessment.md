# Radial mechanical bias permits peripheral opening in a narrow range

Rising internal demand at fixed external supply shifted the first opening from the center to about **0.69 embryo radii** only when a prescribed annular mechanical load was close to the healthy opening threshold and consumption was strongly concentrated in the core. The two outward-increasing load profiles yielded either no opening or an inner contact opening first. This test isolates when an imposed mechanical bias and depletion can work together.

![Load intervals by radial position and the narrow peripheral-first regime](radial_load.png)

## Where can demand affect opening?

For a contact at radius $r$, write its load as $L(r)$ and its stress-dependent opening threshold as $Y(S)$. A demand-dependent opening requires

$$
Y(S_{\mathrm{end}}) < L(r) \leq Y(S_{\mathrm{start}}).
$$

The lower bound ensures that even after stress builds the load can separate the junction. The upper bound ensures that the contact stays closed under the same load at the starting demand. We evaluated both bounds with the uptake rates and fixed supplies in all 432 conditions from the previous synthetic-sphere study.

| Radius / embryo radius | Conditions with a nonzero interval | Largest interval in opening-load units |
|---:|---:|---:|
| 0 | 72/432 | 0.493 |
| 0.40 | 54/432 | 0.326 |
| 0.65 | 12/432 | 0.060 |
| 0.70 | 6/432 | 0.023 |
| 0.77 | 0/432 | 0 |
| 0.85 | 0/432 | 0 |

All windows at 0.65 and 0.70 came from the core-concentrated uptake scenarios. At 0.70 the widest window required a load between **0.977 and 1.000**, with 1.000 the healthy opening threshold. At 0.77 and 0.85 neither resource crossed the inherited shortage reference under any of the tested scenarios. Changing load alone at those depths would therefore also affect the constant-demand control.

## Radial load profiles and the constant-demand control

We set the volume-weighted mean load to 0.78, as in the uniform control, and redistributed it toward greater radii using linear, quadratic and annular profiles. The annulus had a hypothesized load maximum at 0.70 radii and a width of 0.12 radii. A case was classified as peripheral-first only if all contacts stayed closed at constant demand and every site tied for the first event was at or beyond 0.65 radii.

Across the 5,412 primary amplitude and profile combinations, 3,929 stayed closed, 1,277 opened first in the interior, 204 opened at the initial demand, and **2** passed the peripheral-first rule. Both passing amplitudes were in **0.398–0.399**, in the upper core-concentrated condition with restricted supply. The finer spacing found three passing values over the same sampled range. The applied load first exceeds healthy adhesion at amplitude **0.39935** at the peak. A shift of the peak outward to 0.73 radii or a uniform load increase of 0.005 eliminated the peripheral-first outcome over the tested amplitudes. Shifting the peak inward to 0.67 radii moved the passing locations inward as well, to **0.650–0.665 radii**. A uniform reduction in load by 0.005 retained a small window at slightly larger amplitudes.

At the midpoint amplitude **0.3985**, the highest preset load was **0.99953**. The first contact opened at **0.690 radii**, at model time **10.78**. Water began entering at **10.80**, and the pocket retained **0.145 added volume units** by time 30 with resource-dependent pumping. The matched constant-demand and nutrient-to-adhesion-off controls stayed closed. Independent open contacts over the band **0.615–0.720 radii** had sufficient final head to retain fluid in their individual steady balances. The mechanism therefore gives a depth range for inflation, with all angular directions at each radius equivalent and no hydraulic competition among pockets.

## Numerical checks

Independent integration of stress agreed with the main calculation to within 9.1 × 10⁻⁷. Refining the tested radius spacing from 0.01 to 0.005 and halving the amplitude step preserved the narrow passing regime. The two stiff integrators agreed on the hydraulic midpoint events and final volume with differences below 5 × 10⁻⁹. The water and osmolyte budget closed within 1.3 × 10⁻¹⁴. The uniform load recovered the previous center-first or closed outcomes.

This result is conditional on the imposed uptake and load profiles, the shortage thresholds and the fixed spherical geometry. All runs used synthetic fields without image input. The annulus biases opening depth by design. Selecting one angular direction or a dominant cavity requires additional dynamics.

[Registered protocol](protocol.md) · [Full load windows](load_windows.csv) · [Amplitude screen](amplitude_screen.csv) · [Transient results](results.json) · [Numerical verification](verification.json)

Run `python run.py`, `python verify.py` and `python figure.py` in the project scientific Python environment.
