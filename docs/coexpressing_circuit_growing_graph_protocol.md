# Does the t=8 gain switch carry through division?

Extend the [half-FGF4 gain-switch assay](coexpressing_circuit_delayed_gain_protocol.md) from the same 25 initial cells, state, and 20 fixed sensitivity draws to a growing contact graph. Use the previous five-variable kinetics, half secretion, native initial FGF4 stock 0.07 and the same gain increase from 1 to 1.5 at t=8. Pair each growing run with constant gain 1 on the same graph and schedule. Use the complete previous fixed-grid control results as archived references.

## Contact graph and division

Start from the 5×5 periodic square tiling. Split every cell equally along its first axis at t=6 in the primary arm and t=12 in the second arm. Both clocks were chosen before this test to compare cleavage before and after the gain switch, during the preceding assay's coexpression window. Each split produces a 10×5 rectangular contact tiling. From the same predivision t=200 states, split equally along the other axis into a 10×10 square tiling, and also run a matching unsplit 50-cell continuation. Follow both to t=220.

Give each neighboring cell weight proportional to the length of its shared face and give the receiving cell its mean contact length as self-weight. Normalize each receiver's weights to sum to one. This gives exactly the previous five-point averaging rule on the equal square grid. FGF4 production and decay evolve in the local ligand stock throughout. The contact sum controls reception as in the original reconstruction. No diffusion term is added.

Each daughter receives half her mother's volume and half the maternal GATA6, NANOG, receptor and FGF4 amounts. Both daughters therefore inherit her concentrations and ERK fraction at birth, as well as her fixed sensitivity deviation. No new perturbation is drawn at division. The tissue area and total material volume stay constant. The graph grows through prescribed local cleavage events, with contacts fixed between events. This is a periodic contact-graph experiment, with no moving 3D mechanics or embryo time calibration.

## Readouts and controls

- Coexpression uses the previous absolute thresholds. Record the first continuous 0.1-sampled interval with a strict double-positive majority. It passes if it spans at least 15 circuit units and includes the early split. At each threshold also count daughters who remain individually double-positive for at least 15 units after birth within that interval. Score both sides of cleavage.
- Record persistent NANOG- and GATA6-dominant populations at t=100 and at t=200 before the later split. Enroll mothers whose 10-fold dominant profile and positive marker floor remain satisfied at all samples from t=195 through 200. Require at least two eligible mothers in each class to assess both classes within one history.
- Compare the same eligible mothers on divided and uncut continuations. An inherited profile requires both daughters to keep the mother's profile at birth and at every sample through t=210. Report through t=220 separately, and count both, one and neither by maternal class. Consider a history to pass the joint criterion when the coexpression gate passes and at least two families per profile retain both daughters through t=210.
- Run LSODA for every history and repeat both schedules and both gain arms for histories 6101 and 6102 with Radau at the previous tolerances. Require consistent numerical states, first majority durations and final labels. Verify exact contact normalization and recovery of the original square grid, conservation of amounts at births and the volume-weighted ligand budget across all phases. Use a graph-preserving copied context at division as a local RHS equivalence audit.

Treat the 20 sensitivity preparations as the matched units. Concentration copying at birth is the transfer rule; subsequent persistence is the inheritance readout. Hold the kinetics and times fixed after opening the results.
