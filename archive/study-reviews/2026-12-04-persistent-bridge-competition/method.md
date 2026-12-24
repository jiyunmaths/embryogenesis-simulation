# Local bridge network model

Start with the previous sealed, fixed-shape 12-pocket fixture and pressure law. The added network introduces an algebraic fluid junction at each pocket. Adjacent junctions share one edge according to the same nearest-neighbor graph. There are no direct edges to distant junctions. The direct pressure-driven pocket exchange from the original fixture is retained alongside these paths.

Write $V_i$ for added water, $p_i$ for pocket pressure, $P_i$ for junction pressure, and $g_i=V_i/(V_i+V_f)$ for pocket-port conductance. $V_f$ is microscopic film volume. The local junction conductance $B_{ij}$ follows

$$
B_{ij}=G A_{ij}\,[\epsilon+(1-\epsilon)w_iw_j],
\qquad w_i=\min(1,V_i/0.02).
$$

$A_{ij}=1/5$ connects nearest neighbors on the icosahedron and is zero elsewhere. $G$ scales the bridge network relative to the unit total direct conductance of a site. $\epsilon$ sets the fraction of a bridge's conductance when an adjoining pocket has no added water. The pocket port closes as its added volume vanishes, while the junction can still transmit flow to other sites if its bridge edges are open.

The bridge itself stores negligible water, so inflow from the pocket equals net outflow to adjacent junctions,

$$
q_i=g_i(p_i-P_i)=\sum_j B_{ij}(P_i-P_j).
$$

Summing over junctions cancels the edge flows exactly. The pocket loses volume at rate $q_i$, in addition to its original direct exchanges. A pressure drop can therefore move water around a drained pocket while leaving its volume unchanged. For a given configuration, the contribution of the bridge to the rate of the pressure energy is nonpositive. The energy dissipation equals the sum of squared pressure drops times conductances at all ports and junction edges, with a negative sign. This argument holds as the conductances change because the pressure energy depends on the pocket volumes.

Initially the concentration is shared by all fluid. Solute advects with that fluid. Equal concentration is invariant under the closed balances, so the total amount can be reconstructed from the conserved total volume including the microscopic films. Continued pumping, external exchange, bridge storage, and moving walls are excluded from this comparison.

All values use the dimensionless units of the earlier model. The edge multiplier is not a slit width or an experimentally determined conductance. The model starts from already inflated pockets. The 80% rule measures concentration of water in one pocket even when there is a thin open route to the rest of the network.

[Registered design](protocol.md) · [Earlier pocket competition](../2026-12-04-connected-pocket-competition/assessment.md)
