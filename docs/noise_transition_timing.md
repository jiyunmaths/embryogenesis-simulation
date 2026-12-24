# Timing of reference-input, donor and conditional-probe changes

Fixed 13 November 2026 before event calculation.
[Exploratory protocol](noise_transition_timing_protocol.json).

Use only saved arrays from the qualified host-noise/input crossover, retaining
all 24 original preparations, both timesteps, scales 300/100 and both contact
contexts. No simulation, fitting, new signal filter or interpolation is allowed.
Parent endpoints and coarse input means were already known; timing analysis is
retrospective rather than an independent prediction.

Prepend the exact time-100 starting state to the unit-spaced saved trajectories.
The primary event is the first run of five consecutive samples outside the
original N-dominant activity band. Report its run-start interval between the
preceding and current saved times, and separately its confirmation time. A
run beginning at 100 is left-censored; an unconfirmed event is right-censored.
This is a sustained sampled departure, not necessarily a permanent transition
or the original window-average endpoint classification.

Compare that event for the noisy reference host and the noise-free probe driven
by its input. Also record the noisy probe driven by noise-free input, reference
noise-free controls and G-dominant entries of the two conditional probes.

Fixed primary input markers require five consecutive samples showing a 5%
change: noisy versus noise-free input divergence relative to initial F;
enclosed minus one-sided noisy input difference; input decline below initial F;
and donor secretion decline relative to its initial source q(N). A donor G/N
profile marker uses 5% of the original fixed activity bounds. Marker sensitivity
uses 2.5% and 10% at the same dwell; dwell sensitivity uses three and ten samples
at the same 5% marker. These five settings are all reported without selecting
the most favorable one.

Require both compared events to be observed at both timesteps before assigning
an order. Combine their timestep-specific intervals by taking the union. If
the first event's upper bound is at or before the other's lower bound, it
precedes it; overlapping intervals remain unresolved. Censored and inconsistent
cases stay in the denominator of 24 and are reported separately. No sub-sample
precision or significance test is inferred from this ordering.

For observed donor departures, summarize ten saved samples before and ten
starting at the event, retaining unavailable windows. Evaluate ligand input,
G/N, secretion, degradation and conservative neighbor exchange at those saved
states. Compare noise-free reference quantities at the same absolute times.
These are instantaneous rate evaluations and window summaries, not integrated
flux budgets or interventions. The representative plot uses the smallest
original population ID; all other event records remain available.

An independent reader reconstructs events with a plain-loop algorithm, checks
all summaries, exports and source/parent hashes, and does not run an ODE. New
analysis artifacts are saved separately; parent scientific data remain unchanged.
Report timing ambiguity, sensitivity and feedback-related confounding explicitly.
Ordering cannot prove that ligand fluctuations initiated an original transition,
because the input donor also responds to its own noise and changes its secretion.
