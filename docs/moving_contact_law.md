# Moving contact-law comparison

## Question and discriminating outcomes

Does membrane-limited exchange preserve the initiation opportunity recovered
in the frozen history1103 polarity endpoint when chemistry and geometry evolve
together? The accepted frozen comparison found onset at elapsed137.5 under
membrane exchange and no onset by240 under area/distance exchange. Inherited
patterns persisted under both laws. These are predictions to test during
continued mechanics, not assumed outcomes of the moving experiment.

If membrane exchange permits moving onset while distance exchange does not,
the transport constitutive law changes formation in this selected history.
If both fail despite the membrane frozen prediction, evolving geometry closes
that opportunity or otherwise prevents sufficient growth. Spectral records can
identify a loss of instantaneous growing modes but cannot by themselves prove
causality in a time-dependent system. If both form, the frozen distance graph
was insufficient to predict the moving trajectory. Inherited starts separately
test retention over the same window. Preserve every nonformation or loss.

## Fixed comparison

Use the **same** accepted history1103 polarity-only checkpoint at physical
t=258 for every path. It contains16 cells developed under area/distance
transport. There are four scientific conditions, each at dt=0.001875 and
0.0009375: two contact laws crossed with inherited and near-uniform chemistry.
This is **one selected history**, eight numerical paths, no new histories.
Selection is based on the prior frozen result, so this is a discriminating
case study, not an unbiased cohort estimate.

Evolve to t=498 (**240 elapsed units**). Save compact observations every0.75;
retain complete phase fields only for the prepared state, midrun restart and
final state. Start both clocks from the identical source, preserving all phase
carry. Inherited starts also preserve chemical correction. The near-uniform
start reuses the exact accepted frozen 0.1% deterministic, amount-normalized
probe and deliberately resets only chemical correction. Do not reset polarity,
volume targets, geometry or random states. No further division is allowed.

Keep beta=2, Da=0.02, Db=0.55, zero basal production and zero saturation. Keep
polarity contrast0.35; activity-dependent isotropic tension and adhesion
contrasts are both zero in this source. Passive mechanics and the existing
activity-dependent polarity evolution remain active, with conservative
dilution. This mature reset can relax a geometry shaped under earlier chemistry;
it is not development from a membrane-law zygote and does not isolate passive
relaxation from polarity-mediated remodeling.

Use the frozen screen's fixed reference length **0.6292316671875782**:

$$
g^D_{ij}=\widehat A_{ij}/\ell_{ij},\qquad
g^P_{ij}=\widehat A_{ij}/\ell_*,\qquad
\Delta=-M^{-1}K,\quad M=\operatorname{diag}(V_i).
$$

The membrane adapter multiplies the existing retained conductance by
ell_ij/ell_star. It retains the same diffuse area surrogate/contact cutoff,
rebuilds masses from current volumes, and leaves the **separate polarity
alignment matrix unchanged**. No recalibration or exterior flux. The matched
species permeability ratio is27.5. Neither law independently validates contact
area accuracy or describes freely diffusing extracellular ligands.

## Qualification before long paths

Use the previously qualified optimized PyTorch/custom-CUDA mature kernel,
without editing its numerical step. A distinct adapter checkpoint tag prevents
old readers from silently substituting area/distance transport. Save and check
the kernel binary/source provenance, adapter provenance, law and calibration.
Use the accepted single-pass lossless NPZ writer with compression1.

Before **any** long path, all eight exact preparations must pass eight actual
CPU/GPU steps. The CPU implementation constructs membrane area directly from
contact overlaps; the GPU transforms the geometric distance conductance.
Require <=1e-5 chemical-log, polarity, relative-volume and relative-transport
errors and <=2e-5 visible/effective phase errors. Verify identical GPU restart
and replay, unchanged polarity alignment and identical retained contact support.
The initial GPU operator must reproduce its accepted frozen reference within
1e-10 relative norm. Prefix acceptance is scoped numerical evidence, not a
full-window scientific result.

## Full-window checks and outcomes

Run adjacent fine/refined pairs; stop after any failing pair. At all steps,
require positive finite chemistry/geometry, no clipping, volume error<5%,
minimum equivalent radius>=4 voxels and dilution-amount error<=2e-14. At saved
observations, require boundary occupancy<0.01, one connected component per
cell, unchanged lineage/RNG and conservative operator residual<=1e-10. Save
full chemical-uniform spectra, conductance sum, volumes, centers, polarity,
shape axis ratio and concentration arrays. Instantaneous uniform spectra omit
the time-dependent dilution and coupled mechanical Jacobian; they are frozen
diagnostics, not a stability theorem for the moving solution.

At elapsed120, check a serialized restart with eight bitwise-equal replay steps.
Across full-window paired clocks require max chemical-log/polarity errors<=0.01,
relative-volume<=0.005, relative-transport<=0.01, no unmatched observations and
final visible/effective phase error<=0.02. No post hoc tolerance changes.

Report equal-cell SD(log activator), first onset sustained for a full24 units,
and retention throughout elapsed216–240 at thresholds0.05,0.1,0.2. Paired
clocks must agree on classifications and onset times within1.5 units. Report
frozen versus moving outcomes using the already accepted frozen reference;
do not describe a low-contrast finite-time trajectory as a stable equilibrium.
Compare supported growing modes over time as well as total conductance.

All failures are retained. No automatic longer horizon, replacement history,
unregistered perturbation or production-default switch. Pin only the consumed
checkpoint/reviews and numerical dependencies. A saved-data review must check
hashes, source/carry ancestry, operator reconstruction, spectra, conservation,
timesteps and outcomes before claims are accepted. Recorded CPU/restart tests
must be distinguished from independently rerun mechanics in that review.

## Reproduction

The parameterized entry point is `python -m embryo.moving_assays prepare`, then
`CUDA_VISIBLE_DEVICES=GPU-2991ab3d-dcbd-41f3-eac1-133be278f56e python -m
embryo.moving_assays run`, using the deeplearning environment and one BLAS/OMP
thread. The immutable protocol is generated from
[the configuration](moving_contact_law_config.json). Output goes to data4's
`output/studies/moving-contact-law`. A stopped run requires review of its
existing evidence before a separate, explicit recovery protocol.
