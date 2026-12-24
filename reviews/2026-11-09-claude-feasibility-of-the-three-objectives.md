# Feasibility of the three objectives

Claude (Sonnet 5.5), 2026-11-09, about 19:00–19:30 EST. Exploratory and
unregistered. It adds no claim and no gate. The percentages below are my rough
judgments, not computed quantities.

**Basis.** [docs/current_state.md](../docs/current_state.md) and the README as
they stood at about 19:00, plus my earlier reviews in this folder, most recently
[the updates review](2026-11-09-claude-updates-review.md). I read the README's
statement of the three outcomes and the current-state summary again before
writing; I did not rerun any study.

## Verdict

Reading the three outcomes as "how much of embryo organization follows from an
activator–inhibitor system coupled to deformable cells", they differ a lot in
feasibility. They also depend on each other: shape needs identity, and identity
needs chemical organization.

| Outcome | Where it stands | A model-level answer | Matching the embryo |
| --- | --- | --- | --- |
| **Signalling symmetry breaking** | Reached conditionally. Formation and maintenance are separated, and the limits on weak-supply memory are known | About 90%. It is mostly writing up | Low. The Gierer–Meinhardt motif is not a measured pathway, so it has no direct wet-lab counterpart |
| **Cell identity** | Not reached. Roles persist, but every cell can still be switched | About 50–60% in 2–3 months, if the circuit gains bistability and a position signal | About 15–25% as a quantitative held-out prediction |
| **Shape symmetry breaking** | Not reached. The loop is nearly inert (axis excess 0.0071 against a 0.05 gate, feedback below 0.01) | About 40–50% for a regime map in a reduced mechanics model | Under 10% for spontaneous axis formation in a physically calibrated model |

## Cell identity

A model with memory is easy to build, because any bistable switch gives it. The
hard part is agreeing with embryos on three things: coexpression resolving into
EPI and PRE, stage-dependent loss of plasticity, and position dependence.

The data limit this. The early Saiz set is exhausted at four litters, the late
set is closed, and the forecast-time ICM labels needed for the next held-out
test are still an unsent request.

## Shape symmetry breaking

Physically, tension differences between cells do drive sorting. So the
interesting question is whether the chemistry can produce enough tension
contrast. That coupling gain is a free parameter without data. The achievable
claim is a threshold: the gain needed for sorting or an axis, and whether the
chemistry's output reaches it.

Engineering is the second obstacle. The free four-cell mesh is still
unqualified after a week of work, and moving to 16–64 cells with division and
rearrangement in 3D is a long road. A cheaper vertex or agent surrogate is the
realistic route.

## What would move these numbers

- If one small integrated model reproduces three qualitative embryo facts
  without refitting (double-positive resolution, MEK-inhibitor dose direction,
  stage-dependent plasticity), identity moves up a lot.
- If feedback stays inert when the gain is raised to the measured tension range
  (contact tension folds of 1.5–2.8×), I would expect a negative shape answer.
  That is a legitimate result for a project that asks "which aspects follow".

## Hinges on how "achieve" is defined

- **Negative results are answers.** A clear "the loop is inert in this regime"
  answers the question as the README poses it, so the stalled outcomes are not
  failures.
- **The bottleneck is not compute.** It is the number of independent embryos
  (four litters), the lack of a position-dependent signal in the N/G circuit,
  and review attention. About 40 registered analyses in a day cannot all be
  read carefully.
- **Practical order.** Write up outcome 1, build the small integrated model for
  outcome 2, and treat shape as a parametric phase diagram. Claims that need
  embryo-quantitative agreement should wait for the annotations.

## Limits

- The percentages are judgments from the evidence in this folder, and I have
  not tested them against any simulation.
- The shape estimate assumes the free four-cell mesh problems are solved or
  replaced by a cheaper method; I have not evaluated that alternative here.
- The statement that tension differences drive sorting is general knowledge
  about cell mechanics, not a claim I checked against a source today.
- Other sessions edit this repository while I review; files changed after about
  19:00 are not reflected.
