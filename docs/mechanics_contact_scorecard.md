# Mechanics and contact calibration: evidence and stopping decision

**Decision: retain the qualified symmetric-doublet calibration; do not promote
the revised mechanics/contact prototype into development.** Contact-area errors
have large transport consequences, and moving multicell material qualification
still fails. Close the local-defect correction sequence. The subsequent
[conditional reconstruction benchmark](contact_reconstruction_assessment.md)
passes known noiseless profiles and rejects deformed controls. It does not
qualify general contact reconstruction or remove the moving-material failures.
The [curved-interface reference](contact_geometry_assessment.md) also passes
under supplied material topology. The [mechanical event probe](contact_dynamics_assessment.md)
also passes timing/exchange checks under an imposed dry-compliance law. Close
these numerical panels; a physically calibrated contact/medium law and the
moving-material failures still block developmental integration.
The subsequent [physical-input assessment](contact_physics_assessment.md)
reproduces the human static contrast and finds retrospective contact-size
predictability in mouse rupture data. It does not identify a dynamic adhesive
or medium-film law. Pressure brackets and verified sample groups are still
needed before a separate loading/separation prediction can be evaluated.
The bounded deposited-file recovery check now confirms that these inputs are
not established by the inspected tables/first-page metadata. An unmapped
caption pressure bracket is insufficient for force reconstruction. The
[measurement request](contact_physics_data_request.md) defines the next input;
repeat source recovery only when new records appear.

This scorecard separates experimental calibration, numerical verification and
physical accuracy. The new computation only reanalyses sixteen existing
manufactured fixtures with three estimators: 48 area-to-exchange calculations.
It adds no developmental histories, experimental observations or fitted parameters.
The production solver and full ligand dynamics are unchanged.

## What is calibrated, qualified or missing?

| Quantity | Evidence and practical limit | Status and claim boundary |
| --- | --- | --- |
| Human free/contact tension ratio | Fourteen embryos, 44 matched sessions; equal embryo weights using each last shared session. Median alpha = 0.338878, embryo-bootstrap 95% interval 0.256580–0.457921. | Calibration input. Sessions are not stage matched; bootstrap does not cover batch or measurement-model uncertainty. This is not a mouse developmental cohort. |
| Symmetric doublet geometry | Sharp target 140.383 degrees; maximum simulated residual 1.312 degrees versus the registered 8-degree limit. All four paths pass; mesh angle discrepancy 0.002114 degrees, timestep discrepancy below 0.000001 degrees. | Bounded constitutive realization passes. Contact tension was inferred partly from geometry, so angle agreement is not independent experimental validation. |
| Independent interface tensions | Twelve planar energies: maximum relative error 0.09235%, below 1%; independent force discrepancy 8.56e-10. | Bounded material reference passes. It does not qualify a moving junction or cell packing. |
| Moving asymmetric junction with ternary correction | Individual paths 8/8 pass, timestep pairs 2/4 pass, stationarity 0/8 pass, late local suppression 2/4 paths pass. Fine-grid field difference 0.004619 exceeds 0.002; evolved fine interfaces admit energy-lowering extra-phase insertions. | Moving-material qualification fails. Finite-time angle agreement does not establish equilibrium or stability. |
| Local smoothing intervention | All 24 short paths pass numerical gates; selected seeds lose about 98.98%. Seven susceptible sites remain outside the treated region. | Selected-support recovery only. It does not repair the parent timestep failure, nonstationarity or global susceptibility. Stop extending this diagnostic sequence automatically. |
| Contact reconstruction from fields | All twelve saved-field reproducibility comparisons pass; maximum mesh-area difference 0.29227%. None of the three estimators meets every known-area/positive-gap gate. | Repeatability passes; physical contact accuracy fails. Do not hide leakage with a graph cutoff. |
| Conservative exchange algebra | New reanalysis: 192 matrix-exponential comparisons, maximum concentration error 2.22e-16 and relative amount error 3.33e-16, both below 1e-12. All 144 zero-flux reference checks are exact. | Algebra passes. A conservative operator can still transport through an incorrect contact. |
| Explicit supplied-face reference | 32/32 supplied-geometry cases pass after the preserved reporting correction; circular area error at most 0.16056%; all 24 supplied positive-gap cases have zero direct-contact exchange. | Geometric reference passes. The faces are inputs; extracting them from evolving diffuse fields remains unsolved. Its stricter 1% polygon-area limit is separate from the 5% field-extraction limit below. |
| Physical length, time, permeability and signaling route | Source volume units require clarification; no absolute mobility or permeability fit. Direct membrane contact differs from extracellular ligand spread. | Missing. No exchange time in hours, species-specific developmental prediction, or calibrated extracellular FGF transport is established. |
| Developmental integration and new shape claims | Revised material has no qualified volume-constrained asymmetric-doublet/packing progression. | Blocked for this prototype. Historical production-model findings remain conditional on their own method; this reanalysis neither revalidates nor erases them. |

The biological calibration is motivated by the measured increase in human
cell-medium tension during compaction, with relatively steady cell-contact
tension ([Firmin et al., 2024](https://pubmed.ncbi.nlm.nih.gov/38693259/)).
Our coefficient gain 2.213187 (bootstrap interval 1.637838–2.923065) maps the
experimental ratio onto arbitrary prototype coefficients. **It is not a measured
2.21-fold tension increase.** Input choices, source hashes and unit limitations
are in the [experimental target assessment](doublet_calibration_inputs.md).

## How much do contact errors change exchange?

For two fixed, well-mixed cells, let volumes be V1 and V2, concentrations c1 and
c2, permeability P and contact area A. Under direct membrane exchange,

$$
V_1\dot c_1=g(c_2-c_1),\qquad
V_2\dot c_2=g(c_1-c_2),\qquad g=PA.
$$

The amount V1*c1 + V2*c2 is conserved. Concentration contrast q = c1-c2 decays
at rate lambda = g*(1/V1+1/V2), so its half-time is ln(2)/lambda. Thus an area
error directly changes the exchange time even when conservation is exact.

Let r be the estimated area divided by the true touching area, pi*R^2. With
the same volumes and permeability,

$$
\frac{\widehat t_{1/2}}{t_{1/2,\mathrm{touch}}}=\frac1r,
\qquad
L(t_{1/2,\mathrm{touch}})=1-2^{-r}.
$$

The first relation describes a touching pair. For a **positive sharp gap**, true
direct-contact conductance is zero and a finite true half-time does not exist.
Instead, L measures false contrast loss over the reference half-time of the
corresponding touching pair. The calculation uses V1=1, V2=2, initial
concentrations (1,0) and P=1 in model units; these ratios do not depend on those
particular positive volumes or P. For the bulk law g=D*A/ell, the same area
consequences apply only if D and ell remain fixed; distance errors add another
factor. A gap can still support extracellular signaling through a different
physical route, which this direct-contact fixture does not model.

Representative fixture: radius 0.2, spacing 0.0105, interface width 0.0425.

| Estimator | Touching area / true area | Touching half-time bias | False contrast loss, gap 0.25 widths | Gap 1 width | Gap 4 widths |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shell overlap | 1.334690 | 25.08% too short | 57.16% | 45.04% | 4.44% |
| Medium-0.5 rim | 0.999577 | 0.0423% too long | 47.96% | 37.98% | 0% |
| Dominance rim | 0.800940 | 24.85% too long | 39.33% | 0% | 0% |

Across all four radius/spacing combinations, touching-area gates pass in 0/4,
4/4 and 0/4 cases respectively; positive-gap gates pass in 0/12, 4/12 and 8/12.
No estimator passes the complete panel. These manufactured-fixture errors are
much larger than the saved doublets' mesh repeatability error. They establish
a functional limitation of this contact interpretation, not its exact bias in
every historical trajectory. Existing gap tables normalize by each estimator's
own touching area; the table above uses the **true** touching area to calculate
exchange, so those percentages must not be substituted directly.

## Stopping rules and next decision

Keep the original [calibration gates](doublet_calibration.md) unchanged:
touching-area error at most 5%, and inferred positive-gap area **at most 1% of
that estimator's matched zero-gap area**, preserving the original implementation's
inclusive comparison. The registered prose says "below 1%"; no current fixture
lies on the boundary, so this discrepancy changes no result. A future protocol
must state its convention explicitly. Both must pass, alongside saved-field
mesh, timestep and azimuth checks. These existing limits imply useful engineering
bounds; they are not experimental error bars:

- Touching half-time ratio lies in [0.952381, 1.052632]: 4.762% shorter to 5.263%
  longer. A 5% area limit is not exactly a 5% time limit.
- If both gates pass, false contrast loss is at most
  `1 - 2^(-1.05*0.01) = 0.007251625`, or **0.7252%**, over the true touching
  half-time. The leakage gate alone cannot give this bound when touching-area
  accuracy fails.
- Concentration/analytic agreement and relative amount error retain their
  1e-12 tolerance. Concentrations in the new matrix calculation are nonnegative;
  its minimum is exactly zero. These successes cannot compensate for either
  physical contact failure.

The [subsequent bounded CPU benchmark](contact_reconstruction_assessment.md)
compares **one pinned contact reconstruction rule** against known-area and gap
fixtures, adding rotations and subvoxel offsets. It is explicitly conditional on
the assumed profile. For such tests, give reconstruction only sampled fields and interface
metadata: withhold true radii, gap labels and reference faces. Preserve the
registered limits and report errors separately for contacts and gaps. Compare
against the already qualified supplied-face reference, without supplying those
faces to the reconstruction itself. This first benchmark tests the measurement
map; success would still require a subsequent moving-field validation.

An explicit **unresolved** outcome is allowed when finite interface width or
sampling cannot identify contact. Report its frequency by true category; an
all-unresolved algorithm cannot qualify the representation. Unresolved does not
mean biological zero exchange. Before execution, register which cases must be
resolved and the required coverage, without inspecting candidate scores. Do not
launch a threshold sweep or silently select the best rim convention. If the
representation cannot distinguish the required cases, stop and choose explicit
contact tracking or an extracellular transport representation.

For mechanics, retain the parent moving-junction timestep, stationarity,
geometry and seeded/local-stability gates. There is currently no physical
uncertainty budget that justifies waiving those failures. Resume material
corrections only for a declared effect on force balance, geometry or exchange,
with a bounded test and a prospective stopping rule. Another tighter symmetric
angle fit or longer local-defect run does not address the present blockers.

## Reproduction and evidence

Run with the project Python, choosing a **new** output directory:

```bash
python benchmarks/mechanics_contact_scorecard.py --output /path/to/new-directory
```

The script verifies four pinned original JSON inputs, then compares closed-form
contrast decay against a matrix exponential for all 48 estimator/fixture pairs
at four times. This is a reanalysis, not a re-run of the original 132 fields or
moving trajectories. The original reports and acceptance gates are preserved.
An independent Radau audit checks the new exchange consequences separately.

Report, independent audit and PNG/PDF figure:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mechanics-contact-scorecard-v2/`.
The first draft remains in `mechanics-contact-scorecard-v1/`; the final version
preserves the original inclusive gap comparison. No case changes classification
or numerical consequence. The independent audit checks the final report hash.
The figure's clock is the true touching half-time in model units, not biological
hours. Four radius/mesh combinations and 48 calculations are not independent
embryos or developmental histories.

Original evidence: [doublet calibration](doublet_calibration_assessment.md),
[pairwise material and supplied-face reference](interface_contact_reference_assessment.md),
[moving ternary qualification](moving_ternary_stable_assessment.md), and
[local recovery](junction_defect_recovery_assessment.md).
