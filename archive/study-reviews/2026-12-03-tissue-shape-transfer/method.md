# How the tissue-scale transfer was computed

Each reconstruction uses 64 cells from the archived phase-field checkpoint. Its power diagram assigns one candidate pocket to each contact and joins pockets through the same sealed three-cell channel network as the earlier conductance ladder. The conductance scale multiplies both the outlets and the backbone, so its effective matrix scales linearly. Its row and column sums vanish. Water exchanged internally therefore cancels in the total. With pump rate per unit area fixed, each pocket follows

$$
\dot V_i = J_{\rm pump}\,A_{\rm eff}(V_i)-s\,[K P(V,\gamma)]_i .
$$

Here the previously registered effective wall area and regularized Laplace pressure depend on pocket size. Consequently, changing the tension map can change both the water distribution and the total pumping surface, even while the pump coefficient stays fixed. The no-pump arm separates redistribution from filling. The pressure bracket in the [conductance calculation](../../../reviews/2026-12-03-claude-conductance-bound.md) refers to a pocket outlet. Treating it as a common multiplier on all channels is a transfer assumption.

The off arm has $\gamma_i=2$. For a contact between cells $j$ and $k$, the native arm uses

$$
\gamma_i=2+0.25(\rho_j+\rho_k),\qquad
\rho_j=\tanh\!\left[\log(N_j/N_*)\right].
$$

Here $N_j$ is the cell's measured model concentration at the checkpoint. A constant-mean arm removes spatial variation while retaining the mean tension. A shuffle reassigns the same responses among cells within each history. After assignment, a common offset restores the native contact mean because cells have different numbers of contacts. One shuffle per history provides a paired control and does not represent a randomization distribution. NANOG and GATA6 do not evolve during this transfer.

## What the shape calculation measures

The original hydraulic network has no moving outer surface. The exterior readout solves a separate traction-free, linear elastic problem on the archived convex envelope. Each pocket's gain or loss contributes a smoothed local volume strain. The shape of that distribution can move the free surface. For displacement $u$ and local imposed volume strain $e(x)$ the model solves

$$
\nabla\!\cdot \sigma=0,\qquad
\sigma=2\mu\left(\varepsilon(u)-\tfrac13 e I\right)
      +\lambda\left(\nabla\!\cdot u-e\right) I .
$$

The boundary traction is zero. Only rigid motion is fixed. Each Gaussian is integrated over the actual tetrahedra and normalized so that its integral is one. Its width is 0.25 equivalent tissue radii in the primary calculation. The assay also uses 0.20 and 0.35 radii to assess that choice. This is a homogeneous effective tissue, without separate lumen walls, an elastic zona pellucida, tissue viscoelasticity or motion of the hydraulic contacts.

For each endpoint the physical scaling assigns the initial model water an illustrative 1% of the starting envelope volume. It is a necessary assumption because the hydraulics uses relative pocket units. A separate standardized readout applies the same distribution of net gains and losses rescaled to 1% added tissue volume. It measures small-load shape sensitivity even when the literal endpoint load takes the linear model outside its validity range. The ratio is computed from exact, volume-weighted tetrahedral second moments of the displaced envelope. A positive change means more elongated, and a negative change means rounder. Uniform expansion with the same total water leaves this ratio unchanged.

The covariance ratio of the original voxel occupancy is also archived for reference. The finite-element change uses its own undeformed outer hull as its baseline. Subtracting the voxel occupancy ratio from the deformed hull ratio would mix geometry definitions.

## Reproduce

In a new output directory, run `prepare.py OUT`, then `tissue.py OUT` and `load_width.py OUT`, then `assess.py OUT` and `figure.py OUT`. Use the project scientific Python and set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`. The outcome gates and conditional conductances are in the [protocol](protocol.md). The [analytic checks](check_synthetic.py) can also run without checkpoints. The study stores all seven reconstructed inputs, paired per-history outcomes, the primary endpoint volumes and both registrations on data4. The conductance and pump are not calibrated jointly in an independent embryo.
