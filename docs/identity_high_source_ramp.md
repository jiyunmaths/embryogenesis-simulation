# Higher-source full-ligand ramp

The study asks whether a stronger uniform external ligand source moves the
actual, dynamically evolving ligand past a previously identified fixed-input
single-cell coexpression fold, and whether small seeded differences then grow.
It does not impose a ligand concentration, change circuit kinetics, move or
divide cells, or establish biological identity.

The [registered protocol](identity_high_source_ramp_protocol.json) specifies
one peak source of 0.008 per cell-associated signal capacity and model time.
It rises linearly from 0 to 100, holds to 200, falls to zero at 300, and remains
off to 400. A zero-source arm retains endogenous production and ligand loss.
The study compares a finite shared pool with a contact-coupled 16-cell ring,
uses six deterministic initial profiles, and repeats each with BDF and Radau.
All chosen cell and ligand parameters are unchanged from the parent model.

The reference F = 0.0662813505 is a previously measured fold of a fixed-input
single-cell system. First crossing of that ligand value, a nearby root, and
instantaneous full-ligand population-mode rates are reported separately;
none alone proves a fold of the evolving coupled system. Finite-time mode
propagator gains and the previous sustained anticorrelated contrast criterion
are reported in addition to sampled spectra. Shared and ring contexts use the
same uniform forcing; the ring has dynamic local ligand.

The run is limited to two single-thread workers, an inherited 6 GiB virtual
memory limit per process, and a 600-second external wall-time limit. The source
and analysis files, protocol, known fixed-input fold evidence, and common JSON
reporting helper are pinned in the manifest. Incomplete or failed paths are
retained; the method does not search for a source amplitude after seeing the
outcome. The producer and independent audits determine numerical qualification.
