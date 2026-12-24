# An energy-consistent contact-line friction diagnostic

This note defines an experimental mechanics law for a **fixed-topology doublet**. It is motivated by the shape-perturbed rim in the [affine Young-force analysis](rim_affine_young_exploratory_assessment.md) and does not remove or alter that force. A positive line friction is a new, uncalibrated assumption. It is not a claim that biological embryos have this precise law, and a successful numerical test would not by itself validate the law or qualify mechanics for chemistry.

## Surface energy and friction

Let the independent vertex coordinates be $x_i$, the two cell volumes be $V_k(x)$, and the physical energy remain

$$
E(x)=\gamma_m(A_{m,1}+A_{m,2})+\gamma_c A_c.
$$

The two medium surfaces and their single shared interface are counted once. No rim energy or line tension is added. Let $A_i$ be the existing lumped area: one third of the area of every incident physical triangle. For the physical boundary edges of the shared interface that also belong to the boundaries of both medium patches, count each distinct edge once and set

$$
L_i=\frac12\sum_{e\ni i}|e|,\qquad m_i=A_i+\ell L_i.
$$

Interior vertices have $L_i=0$; $\sum_i L_i$ is the perimeter of the interface. The constant $\ell\geq 0$ is a physical/model length fixed across mesh refinement, not a multiple of the changing edge length. For a fixed $\ell$, masses are recomputed as geometry changes. At $\ell=0$ the metric is the existing area metric. In the formula below $m_i$ multiplies all three components of velocity, so the law also damps tangential vertex motion. A normal-only or anisotropic rim law is a different model.

In dimensional form this corresponds to the Rayleigh dissipation potential

$$
\mathcal R(v)=\frac12\sum_i\left(\zeta_s A_i+\zeta_\ell L_i\right)|v_i|^2
=\frac{1}{2\mu}\sum_i m_i|v_i|^2,
\quad \mu=1/\zeta_s,\quad \ell=\zeta_\ell/\zeta_s.
$$

Here $\zeta_s$ is drag per area and $\zeta_\ell$ drag per length; the ratio has dimensions of length. This is a dissipative term, not a new conservative energy. The existing nondimensional mobility and mesh coordinates only support a nondimensional $\ell$ until length, time, tension and drag are calibrated. No empirical value is implied.

## Constrained velocity and energy identity

Write $g=\nabla E$, let the columns of $G$ be the flattened volume gradients $\nabla V_k$, and let $M=\operatorname{diag}(m_i I_3)$. If all $m_i>0$ and $G^TM^{-1}G$ is nonsingular, the friction-weighted constrained gradient flow is

$$
\left(G^TM^{-1}G\right)p=G^TM^{-1}g,
\qquad \dot x=-\mu M^{-1}(g-Gp).
$$

Therefore $G^T\dot x=0$, and the instantaneous energy rate obeys

$$
\frac{dE}{dt}=g^T\dot x
=-\frac{1}{\mu}\dot x^TM\dot x\leq 0.
$$

These identities apply to the instantaneous continuous-time flow. Pressure multipliers must be recomputed using the new metric; reusing area-metric pressures generally breaks volume tangency. The velocity, energy gradient, volume gradients and per-vertex friction should be independently checked. The implementation's finite-step volume retraction and energy acceptance criteria still require separate checks: the infinitesimal identity alone does not prove a time-discrete energy or volume bound, accurate contact area, collision avoidance, or convergence.

## Why this is a bounded diagnostic

For a quasi-uniform local mesh of size $h$, a finite contact-line force density gives a nodal line force of order $h$, while a lumped surface area at that vertex is of order $h^2$. An area-only local mobility can therefore give a line-driven velocity of order $1/h$. With a fixed positive $\ell$, the rim metric contains a term of order $\ell h$, so its local line-driven velocity can be of order $1/\ell$; the corresponding summed line dissipation can remain of order one. Global volume projection, curvature, vertex distribution and evolving geometry also contribute. This scaling is a heuristic diagnostic, not a proof that the full moving surfaces converge.

Comparisons should include the area-only baseline and at least one declared, fixed positive $\ell$, with the same initial meshes, tensions, perturbations and physical times. Test distinct actual accepted timesteps, individual trajectory guards and the preregistered spatial-response criterion. If extra friction makes movement too small to resolve, report an unresolved response rather than a convergence success. A successful fixed-contact doublet screen would still leave contact rearrangement, multilateral junctions, transport, divisions and experimental calibration for separate gates.
