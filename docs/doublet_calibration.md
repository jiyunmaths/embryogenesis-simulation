# Experimental mechanics and contact-transport calibration

Registered 8 November 2026 UTC before evaluating the derived targets or running
new trajectories. This additive study leaves pinned solvers and developmental
chemistry unchanged. Data remain under data4.

## 1. Experimental target and identifiability

Use [Firmin et al. (2024)](https://doi.org/10.1038/s41586-024-07351-x), human
preimplantation compaction, with its publisher source workbooks for Fig. 1 and
Extended Data Figs. 1 and 3. Preserve URLs, files and SHA256 hashes. Do not pool
mouse and human measurements or substitute a universal 150-degree target.

Primary target: from ExtendedDataFig1f/g, match published session means by
(embryo ID, round). For each embryo use the last shared session, then take the
median of the embryo-level ratios alpha=(gamma_cc/2)/gamma_cm. Each embryo has
one weight. Map this to the prototype's coefficient f=0.75/alpha, without fitting
an angle offset. Report all embryo values and a percentile interval from 2,000
embryo bootstrap draws (seed 20261108). Also report first-to-last tension changes
within each embryo, and the corresponding session angle summaries. These are
14 sampled experimental embryos, not 429 independent embryos or new simulated
histories. Last sessions need not represent identical developmental stages.

Cross-check published session summaries against raw rows where available.
The inferred contact tensions and measured angles share inputs through force
balance: angle agreement is a constitutive calibration, not independent
validation. A ratio of mean tensions is not the mean of contactwise ratios;
quantify the difference from session mean angles rather than imposing equality.
Fig1g early/late pooled summaries are descriptive checks, not the fitting unit.
Geometry units must be unambiguous before setting a physical length scale. Record
any unit inconsistency without silently changing it. No hours-per-model-time,
absolute mobility, permeability or diffusivity is inferred from these data.

## 2. Bounded mechanical realization

After target extraction, register its exact value and run an unperturbed supplied
cap doublet at both spacings 0.014/0.0105 and paired timesteps 0.00046875/
0.000234375, ending at 30 with 0.3 sampling and late fields [27,30]. Check the
explicit diffusion bound before launch; an invalid target blocks this panel.
Use the existing float64 PyTorch/custom-CUDA mechanics, radius 0.2, interface
width 0.0425, stiffness 48 and mobility 2. Do not fit material coefficients or
extend the horizon after viewing outcomes. Four paths add zero histories.

Retain the mesh-study numerical, stationarity, core and paired-clock/mesh gates.
The finite-interface geometric angle must be within 8 degrees of the symmetric
sharp-interface prediction 2 acos(alpha), the previously registered tolerance.
Report experimental angle residuals descriptively; no independent biological
validation threshold is invented. Preflight and saved-endpoint eight-step NumPy
checks require phase difference <=1e-10 and exactly equal GPU restarts.

## 3. Contact geometry and conservative exchange

First test contact estimators on manufactured complementary planar profiles and
finite circular contacts; then on all saved late fields of the accepted 2x
coarse/refined paths and, automatically after mechanical audit, the new target.
No transport feeds back into these mechanical runs.

Compare the existing shell-overlap estimator
A_overlap=6 sqrt(2)/epsilon integral u1(1-u1)u2(1-u2) dV against two geometric
readouts: the midplane medium=0.5 rim used by existing cap diagnostics, and the
cell/medium phase-dominance boundary (medium=1/3 at symmetric u1=u2). Extract
star-shaped rims by interpolation along 64 azimuths; check 128 azimuths. Report
both conventions without choosing whichever agrees better. The extrapolated
free-cap fit gives a third sharp-interface proxy. This is a symmetric-doublet
calibration, not a general multi-cell contact reconstruction.

Planar normalization error must be <=1e-6. Manufactured contact radii 0.15/0.2,
spacings 0.014/0.0105 and width 0.0425 must have <=5% area error to count as a
sharp-area calibration. Positive physical gaps 0.25, 1 and 4 interface widths
have zero sharp contact: require inferred area below 1% of the zero-gap area.
Report failure even when it is intrinsic to the finite interface. Do not hide
leakage with a relative graph cutoff. At saved endpoints require relative
mesh-area discrepancy <=5%, timestep discrepancy <=0.5%, and 64/128-azimuth
area discrepancy <=1%. Check all late fields, not only the last one.

For each resolved area construct conservative exchange with M=diag(V), symmetric
G and Delta=-M^-1 K. Report membrane-limited g/P=A separately from bulk two-point
g/D=A/ell; P has length/time units and D length^2/time. Neither is fitted by
mechanical data. For unequal-volume two-compartment fixtures, compare matrix
exponentials with the analytic amount-conserving equilibration solution, require
relative amount error and concentration error <=1e-12, positivity and nonpositive
transport eigenvalues. This validates algebra, not permeability or extracellular
ligand transport. Full ligand dynamics remain the scientific chemistry policy.

## Decision

Keep experimental identifiability, mechanical realization, numerical area
reproducibility, sharp-contact accuracy and conservative algebra as separate
outcomes. A failed contact gate blocks direct-contact promotion even if mechanics
passes. Near-gap ambiguity, unresolved biological transport mechanism, lack of
absolute permeability or ambiguity in physical length remain explicit limits.
No developmental integration is authorized by a doublet-only pass.
