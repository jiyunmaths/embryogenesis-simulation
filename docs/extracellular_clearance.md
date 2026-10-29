# Extracellular degradation and cell-associated uptake

The [route/clearance controls](extracellular_mechanism_assessment.md) show why
loss location matters. This note defines separate physical terms without
choosing an unsupported biological calibration. The implementation is confined
to the frozen N/G/F comparator; it does not change the live GPU model.

## What experiments support

| Evidence | Modeling implication | Limit of the comparison |
| --- | --- | --- |
| In living zebrafish embryos, changing receiver-cell endocytosis changes the Fgf8 gradient. [Yu et al., 2009](https://pubmed.ncbi.nlm.nih.gov/19741606/) | Include a ligand sink associated with living receiving cells; that sink disappears when its cell is removed. | Fgf8 in zebrafish does not determine FGF4 uptake rates in the mouse inner cell mass. |
| FGF4 is among the FGFs that lose stability/activity in culture media; stabilization, including heparin binding, can rescue signaling. The study includes degradation measurements in cell-free conditioned medium. [Buchtová et al., 2015](https://pubmed.ncbi.nlm.nih.gov/25854632/) | Ligand loss need not require a living receiver. Retained extracellular space can retain a bulk loss process. | Culture conditions, extracellular binding and ligand identity matter. These rates cannot be inserted as blastocyst parameters. |
| Short-range FGF4 communication supports robust cell-type proportions in mouse embryonic stem-cell cultures. [Raina et al., 2021](https://pubmed.ncbi.nlm.nih.gov/34651174/) | A signal exchanged between cells is relevant to the N/G/F comparator. | The experiments do not identify our contact-area/distance conductance, clearance split or 16-site geometry. |
| In mouse blastocysts, FGFR1 is expressed broadly in the ICM and FGFR2 becomes PrE-biased; both contribute to lineage establishment. [Kang et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28552559/) | Receiving capacity can depend on cell state and receptor expression. | Receptor expression is not a direct clearance-rate measurement. No N-high/G-high-dependent uptake is introduced here. |
| Endocytic sorting perturbations can change Fgf8 target expression without changing its extracellular gradient. [Nowak et al., 2011](https://pubmed.ncbi.nlm.nih.gov/21258372/) | Uptake, intracellular processing and signaling are distinct. | A linear uptake sink with signaling read directly from extracellular F is a coarse approximation; it omits receptor occupancy, recycling and endosomal signaling. |

These are primary experimental studies supporting separate processes, not
validation of a particular split in this model. The source–sink interpretation
is strongest for Fgf8; the mouse FGF4 comparison remains indirect for clearance.

## Separate amount balances

Use $m$ extracellular sites and $n$ living cells. $C_{ij}=1$ if cell $j$
occupies extracellular site $i$, otherwise zero. Each living cell has one site.
Let $E_i>0$ be extracellular capacity, $F_i$ free extracellular concentration,
$k_{e,i}$ extracellular degradation rate in reference units, and $U_j\geq0$
a per-cell uptake capacity. The frozen signal equation becomes

$$
\tau_F M_E\dot F
=M_E C N-\operatorname{diag}(E k_e)F
-\operatorname{diag}(CU)F-\ell^2K_gF,
\qquad M_E=\operatorname{diag}(E).
$$

| Term | Meaning |
| --- | --- |
| $M_E C N$ | Existing secretion convention; at an occupied site, production is proportional to its reference extracellular capacity and the cell's $N$. |
| $E_i k_{e,i}F_i$ | Bulk loss: proportional to ligand amount in the extracellular site. It can remain after a cell is removed. |
| $(CU)_iF_i$ | Cell-associated uptake: proportional to local concentration and the receiving cell's clearance capacity. Empty sites have no uptake. |
| $\ell^2K_gF$ | Conservative exchange through the fixed extracellular network. |

Physical rates include the common factor $1/\tau_F$. Thus $U_j/\tau_F$ has
volume/time units and $k_{e,i}/\tau_F$ inverse-time units in the corresponding
reference geometry/time system. Uptake removes ligand from the modeled free
extracellular pool; this equation does not assert that internalized ligand
immediately ceases signaling. Linear uptake is an unsaturated approximation,
not an explicit receptor binding model.

The effective concentration-loss coefficient is

$$
d_i=k_{e,i}+\frac{(CU)_i}{E_i}.
$$

The implementation derives this coefficient from the two inputs and rejects
simultaneous aggregate-decay and split-clearance overrides. Its amount check is

$$
\tau_F\frac{\mathrm d}{\mathrm dt}\sum_iE_iF_i
=\sum_i E_i(CN)_i-\sum_iE_i k_{e,i}F_i-\sum_jU_jF_{s(j)}.
$$

Uptake is associated with a cell, not with the existence of an extracellular
compartment. At removal, the cell's secretion, uptake capacity and intracellular
variables disappear; the retained compartment and its initial ligand do not.
If compartment volume changes while the cell and its $U$ remain fixed, $U/E$
changes. Recomputing $U$ proportional to the new volume would erase this physical
distinction and silently impose a different model.

## An exact identification limit

At the intact frozen reference, choose

$$
k_e=\theta,\qquad U_j=(1-\theta)E_{s(j),0},\qquad 0\leq\theta\leq1.
$$

Every intact occupied site then has $d_i=1$, for **every** $\theta$.
The entire N/G/F vector field, Jacobian, formation trajectory and stationary
states are unchanged, not merely the mean signal. Intact-tissue observations
under this frozen closure cannot distinguish these splits. This is a structural
identification limit, not a numerical failure. After removal, occupied sites
still have $d=1$, but vacant sites have $d=\theta$.

The cases $\theta=0$ and 1 exactly recover the previous no-vacant-decay and
retained-decay interventions. Intermediate values are declared sensitivity
settings; $\theta=0.5$ is not an estimated physiological midpoint. The
[bounded experiment](clearance_split.md) tests 0.25, 0.5 and 0.75 without changing
the intact state or selecting only previously successful removals.

Measurements that could identify the split include free-ligand decay in a
matched extracellular environment without receiver cells, combined with
extracellular and internalized ligand measurements in receiver populations.
Receptor/uptake perturbations would need an independent signaling readout,
because trafficking can alter signaling interpretation as well as ligand loss.
Ablation is potentially discriminating only if extracellular volume, topology,
ligand release and residual receptor material are also measured or controlled.
Our clean removal intervention excludes persistent cell debris.

## Contract before moving development

This section specifies requirements, not an implemented moving-field solver.
A future amount state $Q=M_E(t)F$ should obey an equation of the form

$$
\tau_F\dot Q
=C(t)\operatorname{diag}(q_j)N
-\operatorname{diag}(E(t)k_e)F
-\operatorname{diag}(C(t)U)F-\ell^2K_g(t)F.
$$

Here $q_j$ is a cell-associated secretion capacity. At the frozen reference
$q_j=E_{s(j),0}$ reproduces the current source. Its later dependence on cell
volume or expression must be explicit; it must not change automatically just
because an extracellular compartment expands. In concentration form, subtract
$\tau_F\dot M_E F$ from the right-hand side. Otherwise changing geometry creates
or destroys ligand amount unintentionally.

- **Movement:** advect/remap extracellular amount conservatively and use a
  geometric extracellular-channel closure. The present contact graph is only
  a proxy; refreshed cell contacts do not by themselves specify fluid pathways.
- **Division:** partition intracellular amounts and cell-associated secretion/
  uptake capacities under a declared inheritance rule. Conserving parent uptake
  across daughters is a useful initial control, not a validated receptor rule.
  New receptor synthesis or membrane-area scaling must be separate terms.
- **Space changes:** never duplicate ligand when creating sites or discard it
  when merging sites. A nonnegative transfer matrix whose columns sum to one
  conserves amount in a closed remap; explicit loss/export requires a separate
  budget. Capacity must stay positive, with empty-volume limits handled before
  evaluating $F=Q/E$.
- **Qualification:** test uniform compression/expansion, closed remaps, uptake
  removal, conservative division, changing conductance at fixed capacities,
  and stationary-geometry recovery of the accepted frozen comparator before a
  moving biological assay. Include time refinement of the combined update.

No physiology-based choice of $\theta$, receptor-state feedback, extracellular
binding, cavity flow or moving developmental identity is qualified by the
current frozen implementation.
