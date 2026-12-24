# The observed cavity modestly improves local resource delivery in a matched transport model

In the hour-4 geometry of September e1, replacing a region of consuming tissue with the observed cavity raised the modeled oxygen and glucose concentrations in the same surrounding inner tissue. At moderate demand and fixed external supply the gains were **0.37 percentage points of bath concentration for oxygen** and **0.28–0.47 points for glucose** over the permeability and diffusivity sweep. That is about **0.38% higher modeled oxygen uptake** and **0.29–0.48% higher glucose uptake** in the same target. Most of the gain came from removing uptake in the space occupied by the cavity. The contribution from faster diffusion was smaller.

![Concentration changes on matched embryo cross-sections and sensitivity to lumen-to-tissue exchange](delivery.png)

The maps show the change in common tissue relative to a solid fill. The dashed outline marks the cavity. The plot gives the mean change over the three-dimensional inner tissue next to that cavity. The two maps share a scale.

## Matched comparisons

The same outer boundary, bath concentration and common-tissue uptake law were used throughout. The three arms differ only inside the visible lumen mask and at its interface.

| Moderate-demand condition | Near-cavity gain, percentage points of bath concentration | Gain across all common inner tissue | Gain in inner tissue at least 10 µm from the cavity |
|---|---:|---:|---:|
| Stop consumption in the cavity region, keep tissue diffusivity | +0.346 | +0.114 | +0.062 |
| Oxygen, fluid diffusivity 1.5 times tissue, transparent interface | +0.368 | +0.127 | +0.070 |
| Glucose, fluid diffusivity 3 times tissue, lowest tested transfer | +0.282 | +0.072 | +0.027 |
| Glucose, fluid diffusivity 3 times tissue, transparent interface | +0.408 | +0.153 | +0.091 |

For example, the near-cavity oxygen result went from **97.15% to 97.52%** of the bath concentration. The gain from faster oxygen diffusion beyond stopping consumption was only **0.021 percentage points**. With the lowest glucose transfer, the cavity delivered **0.065 points less** than the inert fill. Its net effect compared with solid tissue remained positive because removing uptake in the filled region saved more glucose than the interface resistance cost. The mean benefit in the common inner region beyond 10 µm was smaller than that adjacent to the cavity.

## Dependence on demand and supply

| Assumed demand | Oxygen gain at fluid-to-tissue diffusivity 1.5 | Glucose gain at ratio 3, over lumen–tissue transfer range |
|---|---:|---:|
| Weak, $kR^2/D_t=0.03$ | +0.038 pp | +0.029 to +0.043 pp |
| Moderate, $kR^2/D_t=0.3$ | +0.368 pp | +0.282 to +0.408 pp |
| Strong, $kR^2/D_t=3$ | +2.534 pp | +1.983 to +2.795 pp |

The solid-fill near-cavity concentrations were 99.71%, 97.15% and 77.12% of bath concentration in these three scenarios. The gain therefore exceeded the descriptive 1-point screen only when the model assumed substantial baseline depletion. Under the additional finite external transfer scenario at moderate demand, the representative oxygen and two glucose cases gained 0.586–0.606 points. All 115 matched simulations gave positive near-cavity mean changes, with an overall range of +0.029 to +3.209 points. These are scenarios on one geometry, not independent embryos.

## What the images and equations tell us

The hour-4 mask has an embryo-equivalent radius of 42.66 µm. At 1.5 µm grid spacing the lumen represents 9.44 pL. The primary target is common tissue at least 8 µm below the outer boundary and within 6 µm of the cavity. There are no cell-type labels in this geometry. This is a spatial proxy for inner cells. It also omits the rearrangement of the cells that would occupy a no-cavity embryo. The tissue-filled cavity adds consumption there, whereas the inert-fill control isolates the effect of removing this uptake without adding faster diffusion.

The solver balances diffusion against a sink $kc$ in tissue and zero uptake in the lumen,

$$
-\nabla \cdot (D \nabla c) + kc = 0.
$$

Concentration $c$ is relative to the bath. Finite interface resistance relates the flux to the concentration drop. No nutrient or oxygen is injected directly into the cavity. A zero-uptake case remains uniform even with interface resistance. The oxygen and glucose labels indicate different scenarios for transport. Neither uptake nor lumen-wall permeability was measured in e1. Studies have identified glucose, pyruvate and lactate in blastocoel fluid and different energy metabolism in trophectoderm and inner cell mass. They do not supply the spatial demand or interface permeability used here. [Blastocoel fluid measurements](https://pubmed.ncbi.nlm.nih.gov/8352926/) · [Mouse blastocyst metabolism](https://pubmed.ncbi.nlm.nih.gov/16466396/)

## Verification

The oxygen result at the representative moderate setting changed from +0.366 to +0.370 percentage points over 2.0–1.0 µm grids. The transparent glucose result changed from +0.406 to +0.411 points. Including image-threshold sensitivity, those gains ranged from 0.296 to 0.423 and 0.328 to 0.471 points, respectively. The finite-volume flux and consumption budgets agreed to within $6.3\times 10^{-8}$ in the reported scaled relative error. The absorbing sphere agreed with its exact radial solution and the root-mean-square error decreased with grid spacing. A transparent fluid with tissue diffusivity reproduced the inert-fill control exactly. Tighter solver tolerances changed the selected fields by at most $5.1\times10^{-9}$ of bath concentration.

The calculation supports a small local delivery benefit under the moderate assumptions and a larger benefit if the tissue starts substantially depleted. The observed geometry supplies the shape, while the transport coefficients and uptake are model inputs. No concentration or uptake measurement from an embryo was used to confirm those gains. Only the three previously exposed September e1 inputs were read, with hour 4 used for scoring. The next embryo remained unopened.

[Registered protocol](protocol.md) · [Complete sweep and source fingerprints](scores.csv) · [Geometry summary](results.json) · [Verification](verification.json)

To reproduce in the project scientific Python environment, run `python run.py`, then `python verify.py` and `python figure.py`. Using one OpenBLAS and OpenMP thread avoids overhead on the sparse solves.
