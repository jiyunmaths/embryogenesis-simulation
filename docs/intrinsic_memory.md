# Is the formed regulatory profile stored inside the cell?

The preceding local instruction assay showed that a sufficiently strong cue
can rewrite a profile. That does not establish the absence of memory: switching
from one attraction basin to another can reprogramme a multistable circuit.
The present test instead removes the neighbors, makes the received signal
identical across cells and asks whether distinct, regenerated regulatory
profiles persist and recover after a weak disturbance.

This separates three meanings that must not be combined:

1. **Conditional cell-intrinsic regulatory memory:** distinct intracellular
   states remain stable under the same supplied permissive receptor input,
   without neighbor-specific or self-secreted ligand controlling reception.
2. **Isolated autocrine maintenance:** a cell sustains its profile using its
   own ligand production, with no neighbors or imposed reception.
3. **Ligand-independent maintenance:** the intracellular profile persists
   when receptor input is zero.

The first is evidence for intracellular storage of a regulatory choice under
declared conditions. It is not equivalent to the stronger second or third
property, and none alone validates a biological lineage or function. The
[registration](intrinsic_memory_protocol.json) fixes the comparison before
new transfer outcomes. No parameters are fitted to obtain autonomy.

## Source states and standardized isolation

Use the native, unchallenged initial states pinned in the qualified
`local-profile-challenge-accuracy-v1` archive, not its instructed endpoints.
The same 24 chemical preparations supply one common strict G target and one
common strict N target, selected by the earlier lowest-index rule. Both
inherited source clocks keep their own raw G/N/R/E and their own target
capacity. No cells, solvers, perturbations or clocks add independent histories.

Every cell is transferred to a separate compartment. Standardize extracellular
ligand at the original progenitor value

$$
S_0=0.05854575468468396.
$$

This value was used before formation; it is not chosen from the new outcomes.
Record the medium-reset amount $V(S_0-F_{\rm source})$. Intracellular G/N/R/E
remain unchanged in native and pulse starts. There are no neighboring cells,
spatial transport, noise, division, mechanics or subsequent volume changes.

Three additional starts/interventions distinguish storage from passive copying:

| Variant | Declared change |
|---|---|
| Native | Preserve all four source intracellular coordinates |
| Mix10 | Set $x(0)=0.9x_{\rm source}+0.1x_{\rm progenitor}$ |
| R/E reset | Preserve source G/N; set receptor and ERK to the same progenitor values |
| Pulse | Preserve native state; raise the common input by 10% during elapsed 100–110 |

The progenitor vector is the bitwise-identical initial G/N/R/E of all source
preparations before formation. Mixing can move a profile outside its original
observation band; return is measured dynamically, not imposed. R/E reset asks
whether the G/N distinction survives standardization of these upstream states.
These deliberate changes are recorded as initial interventions, not hidden
production or loss.

## Four contexts with unchanged kinetic coefficients

All contexts retain the same dynamic endogenous ligand:

$$
\dot F=q(N)-k_FF,
\qquad
q(N)=\rho+v_F\frac{N^z}{K_F^z+N^z}.
$$

Only its access to the receptor input $S$ changes:

| Context | Receptor input | Variants |
|---|---|---|
| Common | $S=S_0$, or $1.1S_0$ during the pulse | All four |
| Autocrine | $S=F(t)$ | Native, Mix10 |
| Blocked | $S=0$ | Native, Mix10 |
| No autoactivation | Common input; remove only direct G/N self-activation terms | All four |

In the common and blocked contexts, endogenous ligand still evolves but is
explicitly disconnected from reception. **This clamps receptor input, not
physical ligand concentration.** It introduces no unreported reservoir flux
into the ligand amount balance. The autocrine context retains the full closed
cell-to-ligand-to-cell feedback. The no-autoactivation comparison changes drift
by deleting two specified production terms; it is a model ablation, not an
experimental knockout or a fitted parameter change.

Deleting self-activation also lowers maximum G and N production below their
old strict-band thresholds: 1.202 versus 1.7616 for G and 0.856 versus 1.4848
for N. Losing these bands alone would therefore be a trivial
consequence of the intervention, not proof that memory disappears. The
ablation assessment must additionally compare continuous profiles and whether
both source profiles converge to the same verified stable root. Finite starts
cannot establish the absence of every alternative attractor.

## New isolated-cell budgets and molecular replacement

The source population's cumulative secretion and loss counters cannot be
assigned to a single isolated target. Start new cell-only counters after the
declared medium reset. With fixed target capacity $V$,

$$
Q_0=VS_0,\qquad
Q-Q_0-P_F+D_F=0,
\qquad Q=VF.
$$

Here $\dot P_F=Vq(N)$ and $\dot D_F=Vk_FF$. All counters initially vanish.
Also integrate production and loss for each regulatory coordinate:

$$
V[x(t)-x(0)]-P_x(t)+D_x(t)=0.
$$

The G/N/R removal rates are linear, so any original unregenerated stock is
bounded by $Vx(0)e^{-k t}$. That reference does not apply to nonlinear ERK
deactivation; its counters describe activity flux. Positive memory requires
substantial new dominant-marker production, rather than merely leaving the
initial concentrations in an unchanged register.
This is a within-model accounting test, not measured biological protein turnover.

## Observations and positive evidence

Run to elapsed 200 and read ten-unit G/N means ending at 100, 110, 150 and
200. All cases split at 100 and 110; the native/pulse prefix must match exactly.
Signals and sampled rates are right-continuous at pulse boundaries. Normalize
G/N/R/E by production bounds and F by $S_0$, retaining the same fixed bands:
strict G has $g\ge0.8,n\le0.1$; strict N has $n\ge0.8,g\le0.1$.

The registered conditional-memory criterion requires, within each source clock:

- Both native G/N profiles retain their respective bands at 150 and 200,
  settle near distinct physical stable equilibria and have normalized G/N
  root separation of at least 0.05 RMS.
- Mix10 variants recover their own corresponding native root,
  with maximum normalized G/N/R/E discrepancy at most 0.01 at 150 and 200.
- At 200, integrated production of each dominant marker exceeds ten times
  its initial amount, and the decayed passive-stock bound is reported.

Equilibria use the full physical G/N/R/E/F system, excluding counters and
quadratures. Normalized residual must be at most $10^{-9}$, the largest real
eigenvalue at most $-10^{-6}$, root methods agree within $10^{-7}$ and the
endpoint lies within $10^{-5}$. An unresolved or unstable root does not count
as positive memory; a failed finite root search does not prove that no
attractor exists. The common-input four-variable intracellular spectrum and
the full five-variable spectrum are retained.

The weak pulse tests behavior under the same instruction. Compare its 100–110
G/N response with matched native control; a difference of at least 0.01 between
the G-origin and N-origin response vectors is resolved. Report that behavior
separately from persistence, together with return to the corresponding native
root. A stronger combined flag requires both the conditional-memory criterion
and the resolved response/return. Subflags distinguish native multistability,
weak-perturbation recovery and G/N storage after R/E reset; they cannot replace
a failed stronger criterion.

R/E reset is a further localization test, not a requirement for full-circuit
cell-intrinsic memory: receptor and ERK are themselves intracellular state, and
resetting them can erase genuine memory. A separate stronger G/N-encoded flag
requires return after this reset as well. The distinction is fixed before
any transfer outcomes.

Both source clocks must satisfy a flag for the primary robust preparation
count. All 24 remain in the denominator. Source-sensitive and intermediate
responses remain explicit. These are model-level regulatory memory and
response measurements, not calibrated cell functions.

## Mathematical constraint and numerical qualification

A source-only algebraic precheck derives a stationary obstruction in closed
isolation. Low N implies little self-produced ligand and hence little ERK
activation. Using the invariant receptor/G bounds then contradicts the
production/loss balance required by a strict G equilibrium. This limits what
the present kinetics can explain without supplied input; it is not an
exhaustive classification of oscillations or other intermediate attractors.

There are 12 context/variant combinations × 24 preparations × two source
profiles × two inherited clocks × two solvers: **2,304 cases and 6,912 segments**.
Four single-thread workers use BDF and Radau at relative tolerance $10^{-11}$
and absolute tolerance $10^{-13}$. Within each source clock, normalized
physical paths and observation windows must agree within $10^{-6}$ with zero
categorical decision disagreements. Independent rates, analytic/finite-difference
Jacobians, source copies, medium reset, budgets, windows, root residuals and
spectra are reconstructed. Scientific absence of memory or unresolved settling
is distinct from a numerical failure.

Stop after this fixed comparison, preserving all outcomes. Do not increase
duration, adjust the environment, retarget cells or change kinetic coefficients
to manufacture an autonomy result. A conditional common-input success cannot
be renamed ligand-independent or biologically autonomous identity.
