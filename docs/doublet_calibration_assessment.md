# Experimental doublet and contact-transport calibration: assessment

The four mechanical paths completed in 968 seconds (16 minutes 8 seconds),
including the original audits. Mechanical realization passes. Contact-area
reproducibility and conservative exchange pass, but sharp-contact accuracy
fails. **Do not integrate this prototype into developmental simulations yet.**

This study adds zero developmental histories. Four new supplied doublets and
eight previously accepted paths provide 132 late fields for contact analysis;
these are numerical comparisons, not 12 independent embryos.

## Mechanical realization

The [registered protocol](doublet_calibration.md) uses the median last-session
tension ratio from 14 experimental embryos (44 reconstructed sessions) in the
Firmin source data. Alpha = 0.33887784 gives prototype gain f = 2.21318691 and
a symmetric sharp-interface angle of 140.38296 degrees. The gain is a model
coefficient, not a measured fold increase during compaction. Last sessions are
not stage matched; the embryo-bootstrap gain interval is 1.63784–2.92307.

| Check | Result |
| --- | --- |
| Four mechanical paths | All numerical, intact-interior and late-stationarity gates pass |
| Finest mesh/timestep endpoint angle | 141.69477 degrees |
| Maximum late-window sharp-angle residual | 1.31181 degrees; registered limit 8 degrees |
| Maximum timestep angle difference | 8.05e-7 degrees |
| Maximum mesh angle difference | 0.002114 degrees |
| Maximum interpolated mesh phase difference | 0.003699; limit 0.03 |
| Saved endpoint CPU/GPU probes | Maximum phase error 3.33e-16; all GPU restarts exact |

The corresponding median experimental session mean angle is 139.28486 degrees,
about 2.41 degrees below the finest simulation endpoint. This comparison is
descriptive: inferred contact tensions already use measured geometry through
force balance. It is not an independent biological validation. Two-mesh
agreement also does not establish the zero-interface-width limit.

## Contact and transport: numerical pass, physical failure

All twelve matched contact comparisons pass. Across all four area definitions,
the maximum relative mesh discrepancy is 0.29227%, below the 5% limit;
the maximum timestep discrepancy is 5.49e-8, below the 0.5% limit. Every saved
field passes the 64-versus-128-azimuth check. Conservative two-compartment
exchange agrees with the analytic solution, with maximum concentration error
4.44e-16 and relative amount error 6.95e-16 across the saved fields.

These tests verify reproducibility and exchange algebra, not the physical
meaning of the inferred contact. The manufactured circular interface provides
a known area. At radius 0.2, spacing 0.0105 and interface width 0.0425:

| Estimator | Zero-gap area error | Retained area at gap = 0.25 widths | Retained area at gap = 1 width |
| --- | --- | --- | --- |
| Normalized shell overlap | +33.47% | 91.63% | 64.69% |
| Medium = 0.5 rim | -0.0423% | 94.26% | 68.95% |
| Phase-dominance rim | -19.91% | 90.02% | 0% |

Gap columns are fractions of each estimator's zero-gap value. A positive gap
has zero sharp physical contact in this fixture; the registered leakage limit
is 1%. No estimator passes every area and gap test. The medium = 0.5 rim passes
the zero-gap area tests, but cannot distinguish sufficiently narrow gaps.
Even at four widths, shell overlap retains 4.91% in this example.

On the actual finest target doublet, endpoint areas are 0.167660 (overlap),
0.150759 (medium rim), 0.124300 (dominance rim) and 0.132560 (cap extrapolation),
in model area units. Their reproducibility does not make them interchangeable
or identify which is biologically appropriate. Manufactured errors are not
measured errors in the earlier developmental simulations, which use a different
interface representation.

Membrane-limited g = P A and bulk two-point g = D A / ell both pass the algebraic
test. This does not select the biological transport mechanism or estimate P or D.
Physical length, time and permeability remain uncalibrated; the source volume-unit
ambiguity remains unresolved. Full ligand dynamics remain the chemistry policy.

## Decision and next priority

Close the bounded mechanical realization as a pass and the sharp-contact
calibration as a failure. Preserve both; do not change the acceptance limits or
introduce a graph cutoff to hide leakage. The result concerns controlled doublet
compaction, not differentiation, sorting, inheritance or a new tissue axis.

The next task is to define a contact/transport representation and a mechanical
law that can extend beyond a symmetric doublet. The present additive interface
tensions constrain multicell pair tensions, so a successful symmetric doublet
does not qualify arbitrary differential adhesion or polarity mechanics. First
test independently specified interface tensions, asymmetric contacts/junctions
and known-area/positive-gap transport fixtures cheaply; then check 4–8-cell
packing before one matched developmental integration. Another symmetric target
sweep would not resolve the present blockers.

## Evidence and reproducibility

Original data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/doublet-calibration-20261108`.

The [review archive](../archive/study-reviews/2026-11-08-doublet-calibration/)
contains unchanged original reports, status, a source manifest, the saved-data
reproduction script and its verification result. Input derivation and source
limitations are in the [input assessment](doublet_calibration_inputs.md).
Fresh CPU-only reconstruction reproduced both full reports exactly except their
review timestamps in 134.29 seconds. All 86 pinned sources verified; no failure
files were present. This re-evaluates saved fields and registered gates, rather
than rerunning GPU trajectories or independently repeating endpoint GPU probes.
To repeat it, run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/sji/miniforge3/envs/deeplearning/bin/python
archive/study-reviews/2026-11-08-doublet-calibration/reproduce.py`; by default,
it writes a new temporary review directory without overwriting the archive.
No production solver, registered protocol or completed report is modified.
