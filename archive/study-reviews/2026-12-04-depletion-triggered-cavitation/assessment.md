# Resource depletion can open a contact before water inflates it

The synthetic model produces two distinct transitions. Local oxygen or nutrient shortage weakens adhesion until local mechanical prestress can separate a contact. Afterward, secretion raises the solute concentration in the contact's microscopic wetting film. Water enters once the osmotic pressure difference exceeds the pressure opposing inflation. With resource-dependent pumping, severe shortage opens the contact sooner and can leave it dry.

![Oxygen and nutrient supply regimes and representative inflation traces](mechanism.png)

The phase diagrams summarize long-time behavior while the final supplies are held fixed. The traces show the finite-time integrations. The two white dots mark the moderate and severe joint depletions. All values use dimensionless model units.

## Model

For each resource, start with diffusion and first-order uptake in a sphere of radius $R$. Let $b_i$ be the supplied concentration relative to full supply and $c_i(r)$ the local concentration. The quasi-steady profile is

$$
c_i(r)=b_i\frac{\sinh(\lambda_i r/R)}{(r/R)\sinh\lambda_i},
\qquad \lambda_i^2=\frac{k_iR^2}{D_i}.
$$

Here $k_i$ is the effective uptake rate and $D_i$ the effective diffusivity. Each contact in the pilot is at $r/R=0.7$. Let $d_i=\max(0,1-c_i/c_i^*)$ be the shortfall relative to a local reference $c_i^*$. The combined deficiency is $D=1-(1-d_{\mathrm O})(1-d_{\mathrm G})$. A delayed stress satisfies $\tau\dot S=D-S$. We assume the contact's resistance to separation falls from $Y_0$ to $Y_0(1-\alpha S)$. A bond opens when the preset separating load exceeds that resistance. This depletion-to-adhesion rule is a model hypothesis. The underlying idea that fluid pressure can fracture cell contacts has experimental support. [Dumortier et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31371608/) · [Chan et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31189957/)

An open contact starts with zero added volume $V$ and microscopic film volume $V_f$, with as much solute in the film as in an equal volume of the bath. After opening, active secretion supplies osmolyte at rate $J$. The amount $N$ and volume $V$ obey

$$
\begin{aligned}
c_{\rm lumen}&=\frac{N}{V+V_f},\\
Q_{\rm membrane}&=L_p[(c_{\rm lumen}-c_{\rm bath})-(p_0+\kappa V)],\\
\dot V&=Q_{\rm membrane}-Q_{\rm leak},\\
\dot N&=J-P_s(c_{\rm lumen}-c_{\rm bath})-c_{\rm lumen}Q_{\rm leak}.
\end{aligned}
$$

The osmotic coefficient is absorbed into the units. $L_p$ sets water permeability, $p_0+\kappa V$ represents the pressure needed to expand against the tissue, and $P_s$ describes loss of excess osmolyte. $Q_{\rm leak}$ is zero in the sealed case. At zero added volume, pressure below the influx threshold leaves the film at its minimum volume. The onset of positive water flow is computed as a separate event. The model begins with equal osmolarity inside and outside the film, so opening alone supplies no osmotic head.

We compare a fixed pump with one whose output scales with the product of the local oxygen and nutrient concentrations relative to healthy levels. A stronger-dependence arm squares this product. Healthy pump capacity and contact strength are held fixed across these assignments. In a sealed opened contact with steady supply, the final volume is $\max(0,(J/P_s-p_0)/\kappa)$. This explains the two conditions for a persistent cavity. Adhesion must yield, and the steady osmotic head must exceed the hydrostatic opposition.

## Pilot results

| Condition | Contact opens | Positive water influx begins | Volume reaches 0.02 | Final volume |
|---|---:|---:|---:|---:|
| Full supply, fixed pump | — | — | — | 0 |
| Oxygen depletion only, resource-dependent pump | 3.565 | 3.599 | 4.226 | 0.057 |
| Nutrient depletion only, resource-dependent pump | 3.659 | 3.691 | 4.270 | 0.061 |
| Moderate joint depletion, fixed pump | 4.035 | 4.049 | 4.193 | 0.233 |
| Moderate joint depletion, resource-dependent pump | 4.035 | 4.071 | 4.772 | 0.052 |
| Severe joint depletion, resource-dependent pump | 2.805 | — | — | 0 |
| Moderate joint depletion, pump off | 4.035 | — | — | 0 |
| Moderate joint depletion, adhesion coupling removed | — | — | — | 0 |
| Above-threshold mechanical load, full supply | 0 | 0.013 | 0.157 | 0.233 |

Severe joint depletion did inflate when pump output was artificially held fixed. The loss of inflation in the resource-dependent arm comes from reduced pumping. With the stronger pump dependence, none of the 3,721 supply pairs on the explored steady grid met both the opening and 0.02-volume rules. The seal-leak control opened at the same time as the corresponding sealed contact. Its final volume fell from 0.233 to 0.058. The results therefore depend on the strength of resource control over pumping and on fluid retention.

## Cavity formation and direction

With 12 equivalent directions at the same radius and moderate depletion, all 12 contacts opened simultaneously. Small unbiased threshold differences changed which contact opened first, but all 12 still inflated and the largest ended with about 8.3% of cavity water. When the common supply was set at the opening threshold, the exactly symmetric case remained closed and the perturbed cases opened 3–8 contacts. The largest share reached at most 33%. A head start changed timing in this model. It did not produce a single dominant cavity under the tested conditions.

The contacts are independent local compartments on a fixed synthetic sphere. The pilot has no lateral hydraulic competition, moving tissue, spatial expression of adhesion or tradeoff between pumping sites. Opening is irreversible in this pilot, and the resource profiles do not yet respond to the new cavity. Those assumptions bound the interpretation to opening and subsequent filling.

## Numerical checks

Two stiff integrators with different maximum steps agreed on the 19 time-course conditions. Opening, influx onset, the 0.02-volume readout and final volume agreed to better than $2\times10^{-8}$. The independently calculated wetting time for constant pumping agreed to within $5\times10^{-11}$ model time units. Cumulative water and solute budgets closed within $6\times10^{-14}$. The dry phase was integrated up to the water-entry event before the wet phase, avoiding a discontinuity in the implicit solver near zero volume. At exact threshold equality the sustained stress approaches the opening threshold from below. An equality alone supplies no separating excess load.

[Registered design](protocol.md) · [All trajectories and regime maps](results.json) · [Verification](verification.json)

Run `python run.py`, `python verify.py` and `python figure.py` with the project scientific Python environment. No image files are required.
