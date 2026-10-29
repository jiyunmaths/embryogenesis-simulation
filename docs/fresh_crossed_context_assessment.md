# Fresh-history crossed chemical state and fixed context: completed assessment

**The same fixed chemical environment supports two locally stable target-cell states in every tested context.** Starting with the two selected chemical states leads to different stable endpoints, even when all neighbor concentrations and transport coefficients are identical. This establishes local bistability under maintained environmental support in the sampled contexts, not autonomous cell identity.

[Registered design](fresh_crossed_context.md), [results](../archive/study-runs/2026-10-14-fresh-crossed-context/summary.json), [independent BDF and bracketed-root review](../archive/study-reviews/2026-10-14-fresh-crossed-context/review.json), [implementation](../embryo/fresh_crossed_context.py).

## What was crossed

For the same selected pair in each fresh-history endpoint, use both initial activator/inhibitor concentration pairs under both fixed contexts. A context contains the target's transport exit rate and the chemical input from its own neighbors, held at that background's concentrations. Changing contexts changes incoming supply and outgoing loss together; their separate effects are not identified here.

Repeat this 2-by-2 crossing for untouched, exact-swap and conservative-swap backgrounds, four mechanical endpoint contexts, three histories and both source timesteps. This yields 144 fixed target contexts, each tested with two starts: **288 trajectories nested in three independent developmental histories**. The chemical background labels do not describe new mechanics during the test. Concentrations are transferred, not chemical amounts; this target-only assay has externally maintained reservoirs and is not a closed-system transplant.

## Outcomes

Every fixed context supports distinct stable outcomes from the two starts. Each trajectory ends at either the lower-activator or higher-activator stable equilibrium, and the two starts reach different equilibria within each context. There are no unsettled or intermediate-separation cases. Both source timesteps agree.

| Independent history | Fixed contexts on the fine endpoints | Contexts with two stable outcomes from the two starts | Endpoint two-species log RMS separation |
| --- | ---: | ---: | ---: |
| 1101 | 24 | 24 | 2.242–5.277 |
| 1102 | 24 | 24 | 2.351–5.710 |
| 1103 | 24 | 24 | 2.244–5.363 |

The context counts are nested tests, not independent replicates. Coarse endpoints reproduce the same outcomes. These are continuous chemical states; the calculation does not prescribe two biological identities or show that all possible cell pairs behave this way.

## Equilibrium mechanism

Let a and b be the target's activator and inhibitor concentrations. Write k for its transport exit rate, p for the constant activator input from clamped neighbors, and q for the constant inhibitor input. Then the target equations are:

$$
\frac{da}{dt}=\frac{a^2}{b}-A a+p,
\qquad
\frac{db}{dt}=\beta a^2-B b+q.
$$

Here $A=1+D_a k$ includes activator decay and transport loss; $B=\beta+D_b k$ includes inhibitor decay and transport loss. At equilibrium,

$$
b=\frac{\beta a^2+q}{B},
\qquad
-A\beta a^3+(B+p\beta)a^2-Aqa+pq=0.
$$

The cubic has **three distinct positive roots in every tested fixed context**. Substitution into the original two-variable equations and local Jacobian analysis identify two stable equilibria and one unstable equilibrium at an intermediate activator concentration. Both stable equilibria are reached by the sampled starts; they are not merely algebraic possibilities. Fine-trajectory endpoints lie within 9.15e-13 log RMS of their matched roots.

This supplies a mechanism for the earlier exchange result: the recipient's fixed environment need not impose a unique chemical state. Starting chemistry can select between stable outcomes under the same input. The intermediate unstable equilibrium is not, by itself, a mapped two-dimensional basin boundary; basin extent, switching thresholds and limit-cycle possibilities are not exhaustively characterized.

![Crossed-context trajectories and equilibria](../archive/study-reviews/2026-10-14-fresh-crossed-context/crossed-context.png)

These illustrations use the first registered context in the untouched polarity branch for each history, not selected favorable outcomes. Lines join saved samples at two-unit spacing and do not resolve the entire fast transient. One matched-control start already lies at its equilibrium, so its initial-state marker can overlap the equilibrium marker. The other start relaxes to a different stable equilibrium.

## Verification

Five focused tests pass across the crossed-context and clamp modules, including agreement with the original equations, the isolated positive equilibrium, polynomial residuals and nonbinary handling of unresolved/intermediate outcomes. Every trajectory passes DOP853/Radau agreement; maximum log discrepancy is 8.85e-10, below 1e-5. Maximum coarse/fine endpoint log discrepancy is 5.91e-6, below the registered 1e-3 gate.

A separate implementation reruns **all 288 trajectories with BDF** and verifies the same classifications. It independently reconstructs the local flux and checks all 144 context equilibrium sets using polynomial-derivative intervals and a bracketing root solver, rather than the production polynomial eigensolver. Maximum BDF log discrepancy is 8.85e-10; maximum disagreement in positive equilibrium concentrations is 2.33e-13 in log units. Input and source hashes remain unchanged. No full moving-system stability follows from these local checks.

Production took 37.7 seconds with two one-thread CPU workers; review took 18.9 seconds. Original pending-review production records are preserved, with acceptance recorded separately. Manuscript and results ledger remain unchanged.

## Meaning and next priority

This is evidence for **conditional chemical memory**: the same maintained context allows different locally stable chemical states depending on the starting state. It strengthens the mechanistic interpretation beyond donor-nearer similarity, while remaining narrower than autonomous, inherited or biological identity. The effect also occurs in feedback-off endpoint contexts; it is not uniquely dependent on polarity.

Fixed neighbor support remains essential to the scope of the result. With transport fully removed, the reaction equations at the tested beta have only one positive equilibrium (a=b=1); that algebraic fact does not specify the transition as coupling is reduced or prove global convergence.

**Next:** continue the local equilibrium branches while scaling the full transport exchange, including both input and loss, toward zero. Locate where bistability disappears and verify representative trajectories on either side. This tests dependence on maintained coupling without conflating it with a change in the reaction law. Finite evolving reservoirs and moving-neighbor tests remain separate follow-ups. No subsequent assay is launched here.
