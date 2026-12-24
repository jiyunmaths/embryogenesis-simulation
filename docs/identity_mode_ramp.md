# Coupled population stability and uniform ligand-source ramp

The completed runs, original budget failure and numerical refinement are
assessed in [the results report](identity_mode_ramp_assessment.md).

This fixed follow-up uses the existing published G/N/R/E circuit and explicit
ligand secretion and loss. The starting state is the homogeneous coexpressing
chemical preparation used in the fresh formation study, not a zygote. A 16-cell
ring with uncalibrated contact conductance is compared with a well-mixed but
finite, dynamically evolving ligand pool. There is no physical movement or
division. The complete fixed design and numeric gates are in
[the protocol](identity_mode_ramp_protocol.json).

An external source, the same per cell-associated signal capacity, rises
linearly from zero to 0.0015 over model time 0–100, stays constant to 200,
falls to zero at 300 and stays off to 400. Baseline cells instead receive zero
external source. Endogenous ligand production, degradation and exchange
continue in both cases. The source is imposed and uncalibrated; it is not a
measurement of an embryonic FGF4 time course. Its integrated amount is kept
separate in the ligand conservation balance.

At zero source, a preliminary independent calculation found negative uniform
and nonuniform frozen-mode eigenvalues at the starting coexpressing root. This
was inspected before registration, so the study is not blind to its baseline.
For a homogeneous reference, the 5×5 uniform block includes ligand. Ring
nonuniform blocks additionally contain the corresponding contact-Laplacian
eigenvalue; the shared-pool transverse block has only the intracellular four
variables. A fixed-input continuation parameterizes the coexpressing branch
but records the source needed to maintain each root. The *full endogenous*
Jacobian at that fixed source—not the clamped single-cell Jacobian—is used for
the population spectra. Roots requiring negative external source are flagged;
they do not correspond to the registered nonnegative source ramp. Continuation stops honestly if it loses the branch;
it does not claim a full bifurcation diagram.

Instantaneous eigenvalues along a moving reference are local diagnostics, not
finite-time stability proofs. The study therefore integrates mode propagators
and matched nonlinear perturbations using both BDF and Radau. Six initial
profiles include exact uniform, common, and opposite-sign alternating and
long-wave receptor perturbations; each is applied with and without the ramp
in each context. No stochastic noise is added. The threshold rule measures
sustained anticorrelated G/N contrast, not the stricter marker-band criterion
used in the fresh formation assay or biological identity. One signal history is common to all
cells only in the shared-pool representation; local ligand remains dynamic.
