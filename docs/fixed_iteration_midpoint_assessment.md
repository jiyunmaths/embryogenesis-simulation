# Fixed-iteration midpoint: moving-panel assessment

The [registered panel](fixed_iteration_midpoint_protocol.md) repeated the
previous fixed-bond midpoint experiment with the two-update volume retraction.
All 12 producer paths completed and passed the prescribed numerical and
matched-control gates; all old and new input hashes matched before and after.
The largest old-to-new endpoint difference was 6.30e-14 model lengths, and
the largest absolute difference between work-energy budget curves was
5.27e-12. For the 32-sector paths, endpoint refinement ratios were 4.0068
without load and 4.0048 with load. At 16 sectors the fine difference fell
below the declared resolution floor; the order is unresolved, and the
predeclared absolute-size fallback passed.

The [independent moving audit](../archive/study-reviews/2026-11-16-fixed-iteration-midpoint/independent-audit.json)
passed 266/266 checks across all 12 paths and 1,792 steps. Independently
assembled maximum work-energy residual was 1.14449e-7, maximum relative volume
error 4.00e-15, and maximum retraction-coordinate reconstruction difference
1.56e-15. The fine midpoint endpoints differed from the corresponding adaptive
DOP853 references by 1.10e-12 (16-sector) and 1.70e-10 (32-sector). Those
references solve the same model equations; they are a numerical cross-check,
not independent physical validation or a rigorous error bound.

This panel tests bonded trajectories on two meshes and does not qualify event detection,
opening, contact rearrangements, transport across a gap, the friction law's
calibration, or continuum convergence. The previous strict audit failure is
unchanged; this is a separately registered fixed-iteration method.

The saved paths and partial progress reports are at
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fixed-iteration-midpoint-panel-v1/`.
