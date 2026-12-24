# Static contact-line friction screen

All 18 registered initial-geometry cases pass the static identity checks and
the [independent reconstruction](../archive/study-reviews/2026-11-15-rim-line-friction/static-independent-audit.json).
They cover two manufactured cap shapes, three separately sampled meshes and
three friction lengths. The independent audit also reconstructs a two-step
off-volume retraction with positive line friction; its coordinates agree to
6.67e-16. This establishes that the metric was applied consistently in this
implementation, not that the metric is biologically calibrated.

With physical contact-rim edges counted once, `M_i=A_i+ell L_i` leaves the
area energy and its full gradient unchanged and supplies positive resistance
at rim vertices. For the instantaneous shape-minus-control fractional
contact-area rate, the saved values are:

| Friction length `ell` | 16 sectors | 32 sectors | 64 sectors |
| --- | ---: | ---: | ---: |
| 0 | −0.010981 | −0.022698 | −0.045145 |
| 0.05 | −0.009848 | −0.018404 | −0.030784 |
| 0.20 | −0.007530 | −0.011772 | −0.015797 |

The rates remain mesh-sensitive in this three-resolution calculation, though
the imposed line friction reduces their spread. They are instantaneous
diagnostics, not evidence that the finite-time response or a continuum limit
has converged. The lengths are fixed model units, not measured microns. The
registered moving test at `ell=0.20` is separate and must be assessed on its
own trajectory and independent-audit gates.

The full arrays and result are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-static-v1/`;
result SHA-256 `70348bd49ce5d11380ffc0b7efcbdde0ecb62767881c1a4f4aeab63dc3528418`.
See the [protocol](rim_line_friction_protocol.md) and
[implementation](../embryo/rim_line_friction.py).
