# Stable-arithmetic preflight recovery for the moving ternary test

The first moving-candidate preflight is preserved at
`archive/study-runs/2026-11-08-moving-ternary/qualification.json` and remains failed.
All short trajectories/restarts passed, but raw force differences between Numba
and NumPy reached 2.06e-8, above the 1e-10 gate. The largest discrepancy was in
near-pure fixed exterior fractions, with smaller interior differences up to
4.16e-10. The mismatch also occurs in the unmodified pairwise kernel. No moving
panel was prepared or launched from that failed preflight.

## Same energy, stable evaluation

The original potential is g=1/12+(sum u_i squared) squared/4-sum u_i cubed/3.
Near a pure phase its three order-one terms cancel, leaving a tiny value.
Roundoff in that value is amplified by derivatives of the weighted tension.
Use an exact polynomial expansion instead. Choose the largest component m,
set z=u_m-1, R2=sum_{i!=m} u_i squared and R3=sum_{i!=m} u_i cubed. Then

$$
g=\frac{z^2}{2}+\frac{2z^3}{3}+\frac{z^4}{4}
+\frac{u_m^2 R2}{2}+\frac{R2^2}{4}-\frac{R3}{3}.
$$

Its dominant partial derivative is u_m*(z+z squared+R2); other components retain
u_i*(u_m squared+R2-u_i). These identities hold off the simplex as well: this
is not a constraint substitution or a changed energy. The cubic overlap term,
weighted tensions, face-gradient energy, mobility, clocks and physical gates
are unchanged. The NumPy and Numba implementations both use this expansion and
must pass the **same** absolute force/energy/trajectory tolerance of 1e-10.
High-precision checks include concentrated fractions down to 1e-16 and retain
all prior artifacts. The stable arithmetic is isolated from production code.

## Registered execution

Use every design, physical/precision gate and readout in
[the moving ternary protocol](moving_ternary.md), including its state-scaled
high-precision checks. Only the arithmetic implementation and output root differ.
Run eight paths on four CPU workers at alpha=1, dx=0.02/0.01,
dt=0.00005/0.000025, seed=0/0.001, to model time 6. No coefficient retuning,
implicit restart, clipping, boundary omission or looser tolerance is permitted.

New source modules are `embryo/junction_ternary_stable.py` (NumPy) and
`embryo/moving_ternary_stable.py` (Numba). Save under data4 at
`output/studies/moving-ternary-stable-20261108`. Pin the failed preflight and its
sources as provenance, along with the new sources/configuration/tests/protocol.
Only a passing new preflight permits launch. Passing dynamics would still
require controlled width/boundary checks before cells or developmental adoption.
