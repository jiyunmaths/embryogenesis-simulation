# Why positive basal production excludes stationary patterns at sufficiently weak coupling

This is an analytical consequence of the specified equations, not a fitted
threshold or an exhaustive numerical attractor search. It applies to a **fixed,
finite** graph with nonnegative off-diagonal transport rates and zero row sums,
positive fixed basal production rho, and unsaturated kinetics. It does not assert
that the threshold is uniform as the number of cells or graph geometry changes.

Write k_i=-Delta_ii, with k_max finite. At a positive steady state,

$$
0=\rho+\frac{a_i^2}{b_i}-a_i+sD_a\sum_{j\ne i}\Delta_{ij}(a_j-a_i),
$$

$$
0=\beta(a_i^2-b_i)+sD_b\sum_{j\ne i}\Delta_{ij}(b_j-b_i).
$$

## Bounds that keep every steady state away from the singular boundary

At a cell with minimum activator, the transport term is nonnegative, so
a_min >= rho. The inhibitor equation at each cell also gives

$$
b_i=\frac{\beta a_i^2+sD_b\sum_{j\ne i}\Delta_{ij}b_j}
{\beta+sD_bk_i}
\geq\frac{\beta a_i^2}{\beta+sD_bk_i}.
$$

At a cell with maximum activator, activator transport is nonpositive. Combining
these observations bounds its production and hence its concentration:

$$
\rho\leq a_i\leq a_{\max}
\leq\rho+1+\frac{sD_bk_{\max}}{\beta}.
$$

At the minimum and maximum of inhibitor, its transport has the corresponding
sign. Therefore

$$
\rho^2\leq a_{\min}^2\leq b_{\min}\leq b_i
\leq b_{\max}\leq a_{\max}^2.
$$

For s in a bounded interval, these bounds put **all positive steady states** in
a compact region that stays away from b=0. The lower bound is the essential
difference from the zero-basal model.

## The small-coupling conclusion

At s=0 each cell has the unique positive equilibrium

$$
a_*=1+\rho,\qquad b_*=(1+\rho)^2.
$$

The local Jacobian there has determinant beta > 0:

$$
J_*=
\begin{pmatrix}
2/(1+\rho)-1 & -1/(1+\rho)^2\\
2\beta(1+\rho) & -\beta
\end{pmatrix},
\qquad \det J_*=\beta.
$$

Thus the full uncoupled steady-state Jacobian is invertible. The implicit
function theorem gives a unique equilibrium near the uniform state for
sufficiently small s. The known uniform solution already supplies that branch.

Suppose nonuniform positive equilibria nevertheless existed at arbitrarily
small positive coupling. Choose a sequence with s tending to zero. The bounds
above give a convergent subsequence staying in the positive domain. Its limit
must solve the uncoupled equations, so it must be the uniform state. The sequence
would then contradict local uniqueness around that state. Consequently there
is a positive coupling interval in which the uniform state is the **only
positive steady state**. For the tested beta=2, its reaction trace is negative,
so it is also locally stable for sufficiently small coupling.

This argument supplies no numerical threshold and does not exclude oscillatory
or other time-dependent attractors. It does not prove that every initial state
converges to uniform. With rho=0, the compact positive lower bound fails and
low states can approach the excluded zero-concentration boundary. With changing
graphs, continued division or a continuum limit, a separate uniform-in-scale
argument would be needed.

The [full-network continuation study](network_continuation_assessment.md)
locates particular branch folds and shows that losing one branch need not erase
all patterns at that coupling. This analytical bound explains why alternative
stationary patterns still cannot persist at *arbitrarily* weak coupling for
fixed positive rho on a fixed finite graph.
