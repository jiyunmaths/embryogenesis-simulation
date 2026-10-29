# Extracellular amount kernel: registered numerical qualification

This is a numerical qualification, not a new biological experiment. The goal
is to keep explicit ligand, intracellular amounts and cell-associated secretion/
uptake budgets while capacities and compartment counts change. The live GPU
model remains unchanged. No extracellular geometry is inferred from phase fields.
The [clearance interpretation](extracellular_clearance.md) remains applicable.

## State and equations

Store intracellular amounts $A_i=V_iN_i$, $B_i=V_iG_i$, and extracellular ligand
$Q_j=E_jF_j$. At each geometry snapshot recover concentrations by division by
positive $V$ and $E$. Use

$$
\begin{aligned}
\dot A_i&=V_i\left[\frac{\alpha}{1+(F_{s(i)}G_i/K^2)^2}-N_i\right],\\
\tau_G\dot B_i&=V_i\left[\frac{F_{s(i)}}{1+N_i^2}-G_i\right],\\
\tau_F\dot Q&=C\operatorname{diag}(q)N
-\operatorname{diag}(E k_e)F-\operatorname{diag}(CU)F-\ell^2K_gF.
\end{aligned}
$$

Here q and U are capacities carried by cells, held independent of E during
smooth changes. At the frozen reference, q=E at the cell's site recovers the
accepted concentration model. In concentration coordinates these equations
include -dot(V)/V dilution for N/G and -dot(E)/E for F. The intracellular
dilution law is a declared new extension during volume changes; neither it nor
receptor inheritance is experimentally calibrated by this qualification.

A geometry update alone keeps A/B/Q fixed. A field remap explicitly uses
Q_new=T Q_old, with nonnegative T and columns summing to one. Uniform
concentration is preserved when E_new=T E_old; conservation alone does not
imply pointwise or spatial accuracy. New capacities and the new graph are
caller-supplied. Do not silently normalize transfer columns or clip states.

The conservative division control partitions mother V,A,B,q,U by one fraction
and mother E,Q by a possibly different fraction. The daughters inherit identical
birth concentrations without added noise. Other cells are unchanged; both
fractions are strictly between zero and one. A new conductance graph must be
supplied explicitly. This control assumes total q/U are inherited, without
receptor synthesis. Removal deletes one cell's A/B/q/U while preserving Q,E
and the extracellular graph.

## Registered checks

1. **Frozen recovery:** first qualified removal in each high/low/mixed class,
   by stored case order, in each history 1101–1103 and each split 0.25/0.5/0.75.
   Use both source clocks: 54 accepted source paths, each replayed in amount
   coordinates with Radau and BDF. Preserve the full 240-unit horizon and sampled
   times. Require full-path concentration max-log error <1e-5 against each
   corresponding saved solver, <1e-5 between new solvers and <0.01 between source
   clocks, with identical final N/G labels. Selection is independent of outcome.
2. **Analytical closed exchange:** three compartments with expanding, fixed and
   contracting capacities E(t)=E0 exp(r t), r=0.3,0,-0.3, and g(t)=g0 exp(0.1 t).
   With no source or loss, the generator is a scalar multiple of its initial
   matrix, so a matrix exponential gives the exact trajectory. Integrate to four
   units with Radau/BDF; require relative error <1e-8 and relative total-ligand
   drift <1e-10. Also switch graph support at t=2 with constant capacities and
   compare against the chronological product of two matrix exponentials.
3. **Prescribed coupled geometry and events:** two living cells and three field
   sites, with V0=(1,1.4), E0=(0.2,0.35,0.25), sites=(0,2), q=(0.2,0.25),
   U=(0.1,0.125), k_e=0.5, ell²=0.2, alpha=10, K=0.9, tau_G=0.3, tau_F=0.4.
   Initial N=(2,7), G=(0.8,0.1), F=(3,8,2). Initial conductance edges 01=1,
   02=0.3,12=0.6. Within each segment, E/V vary exponentially with rates
   (0.15,-0.1,0.08)/(0.04,-0.03) and conductances scale by
   1+0.3 sin(1.1 elapsed). At t=1 apply the conservative field map
   [[0.8,0.2,0],[0.2,0.7,0.1],[0,0.1,0.9]], with new E=T E.
   At t=2 divide cell 0: cell fraction 0.4, space fraction 0.65; the new graph
   is W g W^T plus an explicitly assigned daughter edge 0.5. Append the mother's
   geometric rate to the daughters' new volume/capacity arrays. End at t=4.
   These supplied maps and channels are reference problems, not embryo geometry.
4. **Independent concentration reference:** solve the same prescribed problem
   directly in concentration coordinates with both dilution terms. Compare with
   continuous-time amount-coordinate Radau/BDF paths: max-log discrepancy <1e-7.
   Audit every remap/division budget to relative error <1e-10. Record cell q/U
   inheritance as well as molecule amounts and volumes.
5. **Geometry coupling refinement:** the CPU stepper freezes geometry at each
   interval midpoint and solves the stiff amount equations with Radau. Land
   exactly on events. Compare dt=0.1,0.05,0.025,0.0125 against the continuous-time
   reference at common 0.2-unit samples, including event sides. Require final
   finest full-path max-log error <0.001 and consecutive error ratios between
   3 and 5.5 (second-order coupling on this smooth piecewise problem).
6. **Guard checks:** reject zero/negative capacity, duplicate receiving sites,
   negative/nonconservative remaps and invalid division fractions. Test unequal
   cell/space partitioning, split/merge, amount budgets and analytic Jacobians.
   A negative control that averages concentrations rather than transferring
   amounts must visibly fail amount conservation on unequal compartments.

All numerical tolerances are pinned before qualification runs. No gate is
relaxed or reference forcing changed after examining outcomes. Preserve failures
as failures. The reference tests do not count as developmental histories; frozen
replays reuse three existing histories and add no biological evidence.

The production addition is the reusable `embryo.extracellular_amount` kernel.
The bounded registered qualification driver lives in the study-review archive
and uses existing provenance utilities. Store compact outputs in the configured
new data4 directory. A separate saved-data review checks source/input hashes,
reference formulas, full-path comparisons and event budgets before acceptance.
Successful bookkeeping is a prerequisite, not validation of a phase-field-to-
extracellular geometry map, fluid motion, cavity transport or coupled development.
