# Effective instruction, withdrawal and regulatory-profile recovery

This is one bounded functional-response assay after the qualified
[continuation accuracy check](progenitor_crossover_accuracy.md). It uses all 24
newly formed shared-pool preparations at parent time 200, not a selected subset
of opposing patterns. The [protocol](formed_profile_challenge_protocol.json)
fixes inputs, times, definitions and stopping before outcomes.

Every arm retains the same raw G/N/R/E and endogenous ligand concentration,
capacity and cumulative ligand production/loss counters. Parent 190–200 marker
means define fixed source tags for analysis, without changing any cell's
equations. There are no prescribed target proportions or fate-specific laws.

Each preparation receives five continuations: sham; low or high reception for
50 model-time units followed by 100 units without the instruction; and the
same low or high reception maintained throughout all 150 units. All arms
restart their solver at 50, with no state or budget jump. The matched maintained
and withdrawal prefixes must reproduce exactly through 50. The signal recorded
at 50 uses the post-withdrawal, right-continuous convention; the state reached
at that instant includes all evolution under the pulse.

Write F for endogenous ligand and S for the receptor's effective input. Low
reception uses S = 0.25 F. High reception uses S = F + 0.12. After withdrawal
S = F. Endogenous secretion q(N), ligand turnover and every intracellular
variable remain dynamic under every instruction. The additive stimulus is an
explicit intervention on receptor input, not ligand silently injected into the
endogenous mass budget. These signals are uncalibrated model interventions,
not measured ligand doses, drugs or a new physiological mechanism.

The known maximum endogenous concentration bounds the low input below the
previously verified G/coactive branch ends. The high input is always above the
verified N-branch end. These facts motivate the two candidate instructions;
they do not prove switching within the declared duration. No stronger dose or
longer pulse will be added if an instruction is ineffective.

Full BDF and Radau trajectories are computed for all 24 preparations and all
five arms: 240 trajectories, each comprising two solver segments. Analytic
Jacobians are tested by finite differences. Continuous G/N quadratures provide
10-unit means ending at 50, 100 and 150; no sparse-sample average substitutes
for them. Raw four-variable responses and endogenous ligand budgets are also
saved. Every observed and accepted solver state is retained for the physical
and budget checks.

The principal readouts are continuous G/N changes relative to the matched sham,
reported for all cells and for each fixed source N/G/coactive/Other group.
All 24 preparations remain the primary denominator, with eligible preparation
IDs explicit for any subgroup. Cells are nested within preparations.

For the low instruction the targets are source G cells; for high they are
source N cells. An instruction is effective on a target only if its pulse-end
10-unit mean reaches the opposite strict band and both normalized marker
changes exceed 0.1 in the opposing direction relative to sham. Band exit alone
is not opposite-profile switching. Effectiveness is a scientific outcome,
separate from numerical qualification.

Among effectively switched cells, profile recovery requires their original
band and normalized G/N RMS distance at most 0.05 from sham at both later
readouts. Opposite-band persistence requires the opposite band at both later
readouts; proximity to the maintained-cue profile is reported continuously,
without defining the endogenous post-withdrawal state by a forced signal.
The remaining responses are mixed/unresolved. Ineffective targets cannot be
counted as evidence for memory. Continuous trajectories and all coactive/Other
profiles remain visible regardless of these thresholds.

Because the instruction is applied uniformly to the population, it changes
endogenous signal production collectively. Recovery or persistence is therefore
a coupled-population response. It does not isolate autonomous intracellular
memory, establish irreversible commitment, map model coordinates to measured
fluorescence, or validate experimental cell identities. No motion or division
is introduced, and no reserved experimental outcomes are opened.
