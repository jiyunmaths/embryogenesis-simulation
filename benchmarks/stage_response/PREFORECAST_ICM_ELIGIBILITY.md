# Preforecast ICM eligibility: source audit and annotation contract

Scope: inspect source code, pinned repository inventory, extracted column-name
metadata and existing development event identifiers. Do not open fluorescence
arrays or phenotype/ICM annotation data files, or extract/apply terminal assignments
embedded in source code. Do not open reserved outcome data.
The source inspection precedes this document: this is a provenance audit, not
a preregistered biological effect test. No new population is selected here.

Question: does the available source establish ICM membership of the particular
mother cell at its forecast frame, without using later images, descendant fate,
or a terminal ICM flag? A lineage eventually contributing to ICM is not the same
observation as its ancestor occupying the ICM before the forecast.

Inspect the pinned MATLAB loader and trace code, and the separate Python
analysis scripts that refer to intermediate ICM annotations. Verify downloaded
code against repository Git blob hashes. Inventory additional annotation files
without reading their label values; record unresolved dataset/timing provenance
rather than claiming such annotations do not exist. Verify the development
node schema and the four event-ledger hashes. No author code is executed.

## A usable annotation record

Prepare one blank record for each of the 201 existing development events, with
the exact recording, mother node ID and last mother frame. This is an annotation
worklist, not a list of ICM cells. Unknown, TE and ICM must remain distinct.

The initial gate accepts only a direct current-frame image annotation, with:

- the same recording and node identifier as the forecast mother;
- an annotation frame equal to the forecast frame;
- the latest image frame used no later than that frame;
- an explicit ICM or TE assessment, allowing unknown instead of forced calls;
- a documented image/mask source and dataset-to-node identity check;
- a reviewer confirmation that the biological interpretation is supported.

The software validates declarations; it cannot verify that a human was actually
blinded or that a compartment call is correct. Image evidence and review are
still required. An older annotation is not automatically invalid science, but
it needs an independently justified persistence rule; this first gate does not
assume one. No label propagation through a division or backward from descendants.
A validated preforecast classifier could be a later registered alternative; a
centroid ranking alone is not validated compartment membership.

Synthetic tests must reject future-image use, terminal/back-propagated labels,
wrong recording/node, stale annotations, unknown labels and missing provenance.
ICM and TE calls can both pass provenance; only ICM qualifies for the ICM model.
An unqualified record is not a TE call. Test changes to the declaration, not any
experimental labels. Freeze the gate and preserve the blank roster separately
from future annotations.

The existing 201 events require complete future track coverage; that retrospective
quality rule remains disclosed. A preforecast compartment rule would not turn
the whole cohort into a fully prospective sample. Any new cohort must be
registered and its constant baseline recomputed on the same selected events.

## Decision

If no verified current-frame annotations for this cohort are located, close the
audit as **eligibility not established**, not “zero ICM cells.” Keep all-cell
fluorescence results as empirical results. Prepare a concrete annotation/data
request specification; do not contact anyone or download full microscopy without
a separate instruction. No kinetic fitting, holdout opening, or GPU simulation
follows an unavailable eligibility input.
