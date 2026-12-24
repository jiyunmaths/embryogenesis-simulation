# Why refinement changes the initial force response

This note concerns the fixed-bond polyhedral doublet in the exploratory
[nested-refinement diagnostic](../benchmarks/rim_nested_analytic_diagnostic.py).
It explains algebraic properties of that discretization, not an identified
biological mechanism or a validation of its continuum limit.

## Prolongation preserves energy and volume virtual work

Let the coarse vertex coordinates be $x_c$, and let $P$ insert each new edge
vertex at the average of its endpoints. Every parent triangle is split into
four oriented coplanar triangles, and both owners of the contact use the same
midpoints. For any nondegenerate coarse configuration in a neighborhood of
the starting point, the refined geometry represents the same surfaces:

$$
E_f(Px_c)=E_c(x_c), \qquad V_{f,i}(Px_c)=V_{c,i}(x_c).
$$

The chain rule therefore gives, at the starting surface,

$$
P^{T}g_f=g_c, \qquad P^{T}b_{f,i}=b_{c,i},
$$

where $g=\nabla E$ and $b_i=\nabla V_i$. These identities concern **virtual
work on coarse-representable displacements**. They do not assert that the
fine gradient at inherited vertices equals the coarse gradient, or that the
extra fine degrees of freedom have zero force. The volume identities require
the oriented closed cell surfaces to be split consistently.

## The area metric and the dissipation ordering

The implementation assigns to each vertex one third of the area of every
incident physical triangle; a shared interface is included once. Denote the
resulting positive diagonal matrices by $M_c$ and $M_f$, repeated for each
coordinate. For any coarse nodal velocity $v$, the piecewise-linear fine
velocity $Pv$ is its interpolant. Convexity of the squared norm, together
with exact integration of linear functions, gives on every parent triangle
and hence on the whole physical surface

$$
(Pv)^T M_f(Pv)\leq v^T M_c v,
\qquad P^T M_f P\preceq M_c.
$$

For fixed mobility $\mu>0$, the instantaneous volume-constrained dissipation
rate can be written as

$$
D=\max_{v:\,B^Tv=0}\left(-2g^Tv-\frac{1}{\mu}v^TMv\right),
\qquad B=[b_1\ b_2].
$$

The maximizing velocity is the volume-tangent, area-metric gradient descent
velocity used by the model. Prolongation preserves both energy virtual work
and volume tangency. Applying the fine maximization to the prolonged coarse
maximizer and using the metric inequality yields

$$
D_f\geq D_c.
$$

This inequality assumes the same positive mobility, surface tensions,
physical triangle accounting and volume constraints, with exact geometric
subdivision. It does not predict the magnitude of the increase, establish a
divergence rate, or apply automatically if the surface is moved or projected
onto a smooth reference shape. Numerical volume **retraction** is a later
time-step operation and cannot cause a discrepancy in this initial velocity.

## Crease loads and scaling

For an edge of length $L$ on the original polyhedron, let $\nu_j$ be the
outward conormal of each incident physical surface and $\gamma_j$ its surface
tension. The surface-energy gradient at the newly inserted midpoint is

$$
g_{\mathrm{mid}}=\frac{L}{2}\sum_j\gamma_j\nu_j.
$$

Coplanar adjacent facets with equal tension cancel. A dihedral crease or an
unbalanced contact line generally does not. If a nonzero line-force density
persists as edge size $h$ decreases, adjacent triangles remain shape-regular,
and volume-constraint multipliers stay bounded, the line load per vertex is
$O(h)$, its lumped area is $O(h^2)$, and its velocity can be $O(1/h)$.
There are $O(1/h)$ vertices along a fixed-length line, so their total
dissipation can scale like $O(1/h)$. This is a conditional scaling argument,
not a proof for every mesh or a claim about smooth-surface convergence.
Conormal cancellation, pressure constraints, changes in geometry and mesh
quality can change the outcome.

The fixture has $\gamma_{\rm medium}=1$ on each free surface and
$\gamma_{\rm contact}=2.4$. At a three-surface rim, the contact-tension vector
cannot be canceled by the two unit-tension conormals: $2.4>1+1$. Thus, absent
another modeled line force, a nonzero local rim imbalance is unavoidable for
this particular fixed-bond fixture. This observation is not a biological
calibration, nor does it mean that the rim explains the entire mesh effect.

## Post-result numerical check

The [saved exploratory result](../archive/study-reviews/2026-11-15-rim-refinement/exploratory-nested-analytic.json)
records its input and source hashes. Repeated midpoint subdivision preserves
the **same faceted polyhedron**, not a sequence approaching a smooth surface.
No time stepping is performed. The energy-gradient pullback error is
$1.24\times10^{-15}$ relative in norm; the two volume-gradient errors are
$5.76\times10^{-16}$ and $5.91\times10^{-16}$. The midpoint conormal formula
has relative error $9.59\times10^{-15}$.

| Subdivision level | Vertices | Constrained initial dissipation | Maximum initial speed |
| ---: | ---: | ---: | ---: |
| 0 | 459 | 0.26050 | 0.16819 |
| 1 | 1,851 | 2.46179 | 0.37930 |
| 2 | 7,443 | 6.92581 | 0.80080 |
| 3 | 29,859 | 15.89640 | 1.64357 |

The successive dissipation increments approximately double. This pattern is
consistent with the conditional crease argument, but the four levels are an
exploratory observation on one geometry. The prior diagnostic found that the
first increase is not confined to the contact rim. These observations do not
separate all mechanisms or prove that a smooth model is nonconvergent.

To reproduce without overwriting the archived result:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=. \
  /home/sji/miniforge3/envs/deeplearning/bin/python \
  benchmarks/rim_nested_analytic_diagnostic.py --output /tmp/rim-nested-analytic-reproduction.json
```
