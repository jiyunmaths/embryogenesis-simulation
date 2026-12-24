# How much of the early ligand rise is needed?

Keep the same three families and both G-high cell removals. At each
tested handoff time, replay the two-cell signal from removal up to that
time, then use the one-cell signal in the mother and both daughters
through t = 31.5. Test the full early segment, no early exposure, and
every 0.0025 time units between them, without assuming that adding more
exposure always helps. Use the same physical handoff times at both
chemistry steps, evaluating the rule at the start and midpoint of each
substep. A passing branch has both daughters G-high at birth and at every
checked chemistry step through t = 31.5.

For the dense scan, integrate only the target family's marker amounts
with the recorded stage-wise signal, volumes and cleavage transfers.
The marker equations are closed under this prescription because the
classifier depends only on NANOG and GATA6. Run full tissue replays at
both chemistry steps for the first confirmed passing cutoff and the
immediately preceding tested cutoff, plus the zero and full early
exposure controls. Verify the family outcomes and endpoint marker amounts
against the dense scan. Retain the recorded geometry and transport in
the validation replays.

Report the earliest passing tested time for each family at each step and
the earliest time that passes at both steps. Express the cutoff as time
after removal, share of the early interval, and share of the cumulative
ligand excess above the one-cell trajectory, integrated from the saved
fine-step donor trace. These cutoffs describe truncations of these
specific signals in the tested preparations.
