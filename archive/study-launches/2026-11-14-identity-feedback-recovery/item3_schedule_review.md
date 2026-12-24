# Candidate item 3 schedule: implementation and interpretation notes

Read-only design review; no new scientific run, parameter registration or source edit. Candidate: births50/125, intrinsic noise through100, cell-local cue100–150, then withdrawal. This gives one birth during noisy formation and one during instruction/inheritance. It should not be described as two births during initiation unless later observations actually demonstrate that.

## One spatial bridge is sufficient

Only birth50 introduces noisy daughters. After it, use the qualified linear daughter rotation with fractions f and1−f, driven by the existing maternal Gaussian xi and independent branch eta. Both raw coarse draws have independent temporal bridges zeta/theta: fine xi±=(xi±zeta)/sqrt(2), eta±=(eta±theta)/sqrt(2). Apply the same daughter rotation separately at the fine/coarse levels. Spatial rotation and temporal bridging commute mathematically; retain the original raw coarse draws rather than replacing them by a rounded sum of fine draws. Save the first postbirth update and RNG receipts.

At noise cessation100 stop all four Gaussian generators. Birth125 then has no stochastic branching innovation and needs no second-level Gaussian tree. It still needs exact conservative mapping and lineage bookkeeping. A concentration-copying event allocates gene amounts/counters with the daughter capacity fractions; it must not accidentally inherit the equal-amount convention from the mature memory assay.

Integrate four noisy prefixes to100: shared/local × undivided/firstbirth50. Fork sham/pulse only at100, giving eight scientific arms but only four costly stochastic prefix calculations. The deterministic suffix can use segmented BDF/Radau at100/125/150 rather than continuing EM merely to preserve the earlier implementation. Validate this hybrid handoff before scientific interpretation. Samples/windows on event boundaries must have explicit left/right conventions; the pulse cannot affect its own eligibility windows retrospectively.

Shared ligand production after birth must be capacity weighted. Local transport uses the conservative M/K geometry at16/32/64, with zero total amount exchange. Cleavage conserves total capacity16; this is increased cell count without continuous volume growth or three-dimensional motion.

## Keep the instruction cell local

Prefer selecting one CURRENT cell at100, stable strictG in two prior windows and both source clocks, using a fixed index rule. Pulse that cell and its future descendants, rather than selecting an entire original16-cell maternal family: the latter already contains two cells at32 and imposes a different risk criterion. Preserve both original ancestry and a new challenge-parent index, so later daughter retention is unambiguous. Do not use future switching success or native-sham survival to choose targets.

A G profile becoming C/Other is loss, not an effective opposing instruction. Require an actual strictN state and directed continuous G/N displacement at pulse end in every target descendant. Then distinguish original-profile recovery, persistent opposite-state choice and unresolved mixed responses. Actual neighborhood adoption needs measured opposite-context witnesses; an opposite instructed state alone is not evidence of adoption. Report late native-sham failures instead of removing them from the risk set. Track actual production after withdrawal and after the last birth separately from inherited counters.

## Do not mix cohorts by matching numerical IDs

The qualified growing-local/profile/division-mechanism studies use maternal noise seeds2026112301–04 and temporal bridges2026114301–04, with branch6301/7301 streams. Fresh/current formation uses maternal20261114101–104 and bridges20261114201–204. These are different chemical preparations despite identical IDs0–23 and identical initial concentrations. Reuse an old growth prefix only with its own matched shared/undivided references, or integrate a new matched first-cleavage prefix for the current cohort. This decision must be explicit before freezing.
