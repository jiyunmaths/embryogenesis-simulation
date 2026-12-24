# Review of the six studies from the night of 13–14 November

Claude session, 14 November 2026. Covers `progenitor-transport-crossover-v1`,
`progenitor-crossover-accuracy-v1`, `formed-profile-challenge-v1`,
`formation-feedback-control-v1`, `profile-partition-v1` and
`growing-profile-formation-v1`. I changed none of their files. My own checks
below are post hoc, unregistered and run at one timestep.

## Verdict

The numbers reproduce. Three of the six headline results are weaker than they
read, because the outcome was fixed by the design or by a confounded
intervention:

1. **Division study.** The gain from 17/24 to 24/24 comes entirely from the
   stronger noise assigned to the smaller daughters. Division without the
   stronger noise gives no gain.
2. **Instruction and withdrawal study.** Recovery was impossible by
   construction, so 0/89 and 0/147 say nothing about memory.
3. **Feedback study, self-activation arm.** With self-activation held constant
   each cell has a single state at every ligand level, so no pattern could
   survive the noise-free chase.

The crossover result and the constant-secretion arm are informative. The
partition result is correct but a mild test.

## What I recounted

From the saved arrays, without the producers' analysis code:

| Study | Recounted | Matches the assessment |
|---|---|---|
| Division | opposing before the event 5; retained 17 and 24; new formation 12/19 and 19/19; capacity fractions; 147/89/148 and 333/328/107 cells | yes |
| Feedback | opposing 17/20/20, 0, 0; final cells 147/89/148, 358/0/26, 0/0/384, at both steps | yes |
| Crossover | opposing at 50 and 100: 20, 3, 0; source 147 N, 66 G, 159 coexpressing, 12 other; G cells to 66 G / 9 G, 44 coexpressing, 11 N, 2 other / 66 coexpressing; all 147 N kept | yes |
| Challenge | band counts at 50/100/150 for all five arms | yes |

The 119 tests in the thirteen new or touched suites pass (9 s). I did not
recount the partition study or the accuracy check.

## 1. The division effect is a noise-strength effect

The registered law gives each daughter concentration noise proportional to
`1/sqrt(Omega*V)` with V = 0.45 or 0.55. That roughly doubles the noise variance
after time 50. The earlier formation matrix already showed that the noise scale
decides the outcome (0/24 at 300, 17/24 at 100).

I reran the 24 preparations with the registered seeds at the coarse step and
added two arms. Script and log:
`/tmp/claude-1000/-home-sji-Documents-Programming-Python-embryogenesis-simulation/7bab4e6a-838c-4c12-b339-2ac66243e4ec/scratchpad/grow_decomp.py`
and `grow_decomp.log` in the same folder.

| Arm | Opposing at 100/150/200 | Retained | Final capacity N / G / coexpressing | Preparations with coexpressing cells |
|---|---:|---:|---:|---:|
| Undivided (registered) | 17/20/20 | 17 | 38.3% / 23.2% / 38.5% | 24 |
| Divided, capacity-scaled noise (registered) | 24/24/24 | 24 | 43.4% / 42.5% / 14.1% | 20 |
| Divided, noise kept at the mother's level | 14/19/19 | 14 | 38.2% / 20.3% / 41.5% | 24 |
| Undivided, noise variance doubled after 50 | 24/24/24 | 24 | 43.2% / 43.5% / 13.3% | 19 |

The two registered arms reproduce exactly. The fourth arm matches the divided
arm almost cell for cell in aggregate, with no division at all. The third arm
is slightly below the undivided baseline.

So the supported statement is: a doubling of noise variance from time 50 raises
retention from 17/24 to 24/24 in this cohort. The title "profiles can form
across one prescribed division" is true but the division itself contributes
nothing measurable here. The assessment says the two cannot be separated; they
can, and the answer is one-sided. Whether smaller cells really have that much
more noise depends on the uncalibrated scale, which is the same open input as
before.

## 2. The withdrawal test could not have shown recovery

At the end of the 50-unit pulse the largest within-preparation spread of the
window means is 4.6e-15 (low cue) and 3.2e-13 (high cue). Every cell is in the
same state, the cue is uniform and the chase has no noise. Identical cells
under identical equations stay identical, so the original mixed allocation
cannot return whatever the circuit's memory properties are. The state map
found one stable uniform state, the coexpressing one, and that is where both
arms end.

The assessment notes the homogenisation but still calls the result "a
substantive negative test of recovery". It is a correct demonstration that a
strong uniform cue erases the pattern. It is not evidence about memory. A test
that could show recovery needs either a cue applied to a subset of cells, a
cue that leaves cells distinguishable, or noise in the chase.

## 3. Feedback study

**Self-activation arm.** I integrated one cell at fixed ligand from five
starting points with the two self-activation terms held at their progenitor
values. At every ligand level from 0.03 to 0.12 all starts reach one state.
Normalised (g, n) runs from (0.255, 0.973) to (0.897, 0.294), so neither strict
band is reachable at any input. In a shared pool every cell sees the same
ligand, so after noise stops all cells converge. 0/24 and 384 coexpressing
cells follow from that alone. With the intact equations the same scan gives
three states at 0.0585 and 0.063, two from 0.07 to 0.10 and one at 0.12.

**Constant-secretion arm.** This one is informative. Ligand stays at 0.05855,
so the cells are independent. Noise moves 358 of 384 to N and none to G, which
fits the progenitor sitting 1.8% above the N-side fold. G cells appear only
when N cells raise the shared ligand. That is the mechanism of the pattern in
the shared pool and is worth stating directly: N cells form by noise, and the
ligand they add pushes some of the rest to G.

"Complementary roles" overstates the symmetry. One arm removes bistability,
the other removes the coupling that creates G cells.

## 4. Crossover and accuracy check

The result stands: on the ring 44 of 66 G cells become coexpressing and 11
become N; on degree six all 66 become coexpressing; no N cell changes. My
reading (not tested) is that a G cell secretes little ligand, so with local
transport its own neighbourhood falls out of the range that supports G. Final
ligand spans 0.054–0.103 on the ring and 0.059–0.097 on degree six, against
0.060–0.063 in the shared pool.

The accuracy check is an honest way to handle the failed gate: the original
stays unqualified and the new pair is registered separately. Its new coarse
arm is the old fine arm, so it adds one new step size. That is enough for the
stated purpose.

## 5. Partition

Correct, and the copied arm is rightly labelled an algebraic control. The
±10% concentration change moves the shared ligand by at most 0.00012 and
profiles by at most 0.0006. The test shows the mature states are not fragile.
It does not probe how large a partition error they tolerate.

## 6. Process

- None of the six registrations contains a forecast. The project rule is to
  register a forecast before outcomes. Items 1–3 above would each have been
  predicted from the state map, which is the value of writing the forecast.
- Six registered studies ran between 23:40 and 01:20, each designed after the
  previous outcome. Each is bounded and separately registered, so the rule is
  met in form. In substance this is one adaptive chain on the same 24
  preparations.
- All six use the shared pool at noise scale 100 as the source. That is the
  only cell of the earlier formation matrix where patterns form, so every
  later conclusion is conditional on it.

## Where this leaves the identity question

Established so far, at noise scale 100 in a shared pool:

- N cells form by noise near a fold; G cells form through the ligand that N
  cells add; a coexpressing population remains.
- The pattern needs shared or long-range ligand to keep its G cells.
- A strong uniform cue erases it.

Not yet tested: whether a formed cell keeps its state when only it, or only
its surroundings, are changed. The withdrawal study did not test this, and
neither did the division studies.

## Suggested next step

One of these, not both at once:

1. Add the two missing arms to the division comparison as a registered
   control (division at mother-level noise; no division at doubled variance),
   with a forecast, so the record carries the decomposition in section 1.
2. A cell-local challenge on the mature shared-pool states: apply the low or
   high reception change to a few tagged cells only, withdraw, and ask whether
   those cells return. This is the first design in the series whose outcome is
   not fixed in advance.
