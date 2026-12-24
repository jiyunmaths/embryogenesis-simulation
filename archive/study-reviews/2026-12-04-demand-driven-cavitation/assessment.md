# Rising internal demand opens a contact only in core-concentrated scenarios

With the bath held fixed and oxygen demand raised from the published morula mean to the blastocyst mean, no contact opened in the primary synthetic embryo. **All 216 uniformly consuming scenarios stayed closed**, even at the upper uptake rate and with added resistance from diffusion outside the tissue. Concentrating the same total uptake inside a sphere of half the embryo radius changed the outcome. In 30 of 216 such scenarios at least one sampled internal contact crossed the opening threshold. The qualifying contacts lay at or within 0.4 embryo radii.

![Opening thresholds as a function of contact depth and final filling in the upper core-only case](demand_thresholds.png)

The left panel shows the steady oxygen uptake threshold with glucose uptake held at the endpoint in each case. The right panel shows added fluid remaining at model time 30 in the core-only case with upper uptake and restricted supply. The shaded band depicts the reported blastocyst mean ± SD. That band supplies scale for the stress test and is not a confidence interval on a cavitation threshold.

## What was simulated

The sphere has a 40 µm radius. Whole-embryo oxygen uptake rose from 1.38 to 3.44 fmol/s in the main comparison. The 5.51 fmol/s sensitivity is the upper end of the reported blastocyst mean ± SD. These rates come from different developmental stages. The ramp in model time is an assumption. [Date et al., 2011](https://pubmed.ncbi.nlm.nih.gov/21955755/)

The representative glucose scenario ramped from 0.5 to 3.5 pmol/h. The final value is an order-of-magnitude anchor based on the measured capacity of the facilitated uptake component. We also used zero or 7 pmol/h. Glucose and oxygen were varied independently. Tissue radius, diffusivities, external concentration and stress sensitivity were assumed. [Gardner and Leese, 1988](https://pubmed.ncbi.nlm.nih.gov/3076862/)

To impose a whole-tissue rate $Q$, we chose the first-order uptake coefficient $k$ in the consuming region of radius $a$. With diffusivity $D$, write $x=a\sqrt{k/D}$. The exact flux is

$$
Q=4\pi aD C_a(x\coth x-1).
$$

The concentration $C_a$ at that region's edge is obtained by subtracting the steady diffusion drop across any nonconsuming tissue shell and, in the far-field variant, the drop across the external medium. Each case holds its external concentration fixed throughout. The imposed flux was feasible in all 432 cases. The calculation preserves the pilot's adhesion threshold, delay and water and osmolyte balances. Pump strength is either fixed, scaled by the product of local resource concentrations relative to their initial values, or scaled by that product squared.

## Opening thresholds and retained volume

| Demand pattern and transport assumptions | Oxygen uptake needed to open at the center (fmol/s) | At 0.4 radius | At 0.7 radius |
|---|---:|---:|---:|
| Uniform, primary | 23.97 | 28.63 | 47.76 |
| Uniform, restricted supply and upper glucose uptake | 9.82 | 10.86 | 13.94 |
| Core concentrated, primary | 5.33 | 7.62 | 23.87 |
| Core concentrated, restricted supply and upper glucose uptake | 3.25 | 4.41 | 10.11 |

Primary transport uses fixed surface concentration at 50 µM oxygen and 0.2 mM glucose. Restricted supply adds steady outside diffusion resistance at the same far-field concentrations and uses 0.7 times the primary tissue diffusivity. The primary uniform tissue finished at **93.3% of external oxygen and 99.0% of external glucose at the center**. Concentrating the primary uptake inside half the radius lowered central oxygen to **73.3%**, and the center remained below the opening threshold in the primary parameter combination.

In the upper core-concentrated condition, the lower central resource availability helped the contact open and reduced the subsequent pump output. With resource-dependent pumping the center opened at **7.32**, reached added volume 0.02 at **7.79**, and drained by **12.15**. At 0.4 radius, opening occurred later at **10.13** and the contact retained **0.038 volume units** at the end. The center, 0.1 and 0.25 radii all drained under that pump law. With fixed pumping, each of those opened sites retained about **0.233 units**. With the stronger resource-dependent pump, no opened site in that condition developed added fluid volume. The model can therefore separate the first site to open from the sites that remain inflated.

Across all 90 opening-capable contact scenarios, fixed pumping retained an added volume of at least 0.02 in **90/90** by time 30. The resource-dependent and stronger-dependence pumps retained that volume in **72/90** and **6/90**, respectively. Eleven and eighteen pockets, respectively, admitted water and subsequently drained back to the film. These are parameter and depth comparisons in a synthetic geometry. A blank threshold at a large radius in the figure means the required oxygen uptake could not be reached before the consuming region would hit zero oxygen at its boundary.

## Controls and scope

The original external-deprivation positive control opened and inflated. Setting the depletion-to-adhesion coupling to zero prevented the opening in the upper core-only condition. Water could return to the minimum film volume after initial inflation. The solver used explicit entry and drainage events and accounted for water and solute across the transitions.

The radial uptake profile is imposed and no images are used. A first opening at the center follows from spherical symmetry, radially monotone depletion and identical contact mechanics. A later retained pocket at 0.4 radii shows a possible difference in preferred depth between opening and inflation. Every angular direction at that radius remains equivalent. The result establishes neither a preferred direction nor a single dominant lumen. The model has no moving cells or inter-pocket fluid exchange.

Independent quadrature matched imposed uptake within a relative error of 6.6 × 10⁻¹⁴. Thirteen finer BDF checks agreed on phase outcomes and differed by at most 1.3 × 10⁻⁷ model units in event time or final volume. Water and osmolyte budget residuals were below 3.8 × 10⁻¹⁴ across the 354 model time courses.

[Registered protocol](protocol.md) · [Screening table](screen.csv) · [Dynamic readouts and thresholds](results.json) · [Independent numerical checks](verification.json)

Run `python run.py`, `python verify.py` and `python figure.py` in the project scientific Python environment. The analysis reads the prior model functions and uses no image inputs.
