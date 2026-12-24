# Contact size predicts rupture force, but contact kinetics remain unidentified

The [physical-input audit](contact_physics.md) reads all seven Firmin human
source workbooks and two mouse doublet analysis workbooks. Their nine hashes
match the pinned inputs. The calculation completes in **0.21 seconds on CPU**
and reproduces exactly from archived copies. No mechanical trajectories or new
developmental histories are generated.

## What the human data identify

Raw-row reconstruction reproduces the existing 44 matched sessions from
fourteen embryos and alpha = 0.3388778397904557. The reduced quasi-static
interfacial preference is

$$
\frac{W_{\rm eff}}{2\gamma_{cm}}=1-\alpha=0.661122,
\qquad\text{embryo-bootstrap 95\% interval }[0.542079,0.743420].
$$

The median embryo-level absolute contrast is 2.033884 nN/micrometre. This uses
the published tension units, without assigning a physical length or time scale
to the prototype. The normalized and absolute medians are distinct estimands.
Contact tension combines cortical and adhesive contributions: this effective
contrast is **not a molecular adhesion-energy measurement**. It does not
identify mobility, separation strength or fluid drainage. The existing angle
comparison remains a constitutive calibration with shared inputs.

The newly inspected recovery tables contain useful biological interventions:

| Human intervention, six embryos each | Control mean angle | Drug mean angle | Three-hour recovery mean angle |
| --- | ---: | ---: | ---: |
| ML7 | 132.497 degrees | 106.037 degrees | 142.960 degrees |
| EDTA | 141.309 degrees | 86.854 degrees | 143.962 degrees |

These are equal-weight means of embryo means. Every embryo increases its
mean angle after washout; some overshoot baseline. Raw contact counts and
published per-embryo summaries reconcile. These are three serial distributions,
with neither tracked contact identities nor intermediate recovery curves.
Their embryos overlap the main Fig. 2 intervention cohorts, but individual
contacts cannot be joined. They do not supply mechanical force-unloading data.
These recovery outcomes have now been inspected and are not a pristine test set.

## First comparison against measured mouse contact strength

The [de Plater et al. study](https://doi.org/10.1016/j.bpj.2024.03.028)
and its [deposited analysis](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD1057)
provide **88 distinct doublet rupture endpoints**; separation duration is
available for 85. The exported contact length is a diameter. Recomputed
perimeter, area and rupture tension agree with that interpretation to roundoff.
These mouse measurements are not pooled with the human tension calibration.

The following comparison withholds one source-ID group at a time. Each training
group has total weight one. Each relation has one fitted coefficient and no
intercept. Scores give equal weight to the fourteen source-ID groups.

| Retrospective relation | Mean group absolute error | Square root of mean group squared error |
| --- | ---: | ---: |
| Constant force | 21.566 nN | 27.867 nN |
| Force proportional to contact radius | **15.430 nN** | **19.612 nN** |
| Force proportional to contact area | 18.629 nN | 22.543 nN |

The radius relation reduces mean absolute error by **28.5%** relative to the
constant reference and beats the area relation in nine of fourteen groups.
The full-data group-balanced coefficient is 5.01277 nN/micrometre. This is
protocol-specific empirical rupture force per radius, not the interfacial
surface tension or the human effective energy contrast.

This is a retrospective diagnostic motivated by already inspected literature.
Pooled force correlations with radius and area are nearly identical, 0.773997
and 0.773136. The error comparison alone does not establish a perimeter-based
molecular mechanism, a universal contact law or prospective predictive success.
No experimental error model or biological acceptance threshold is fitted here.

## Source discrepancies and independent checks

Preserve all 88 raw records. Raw two-hour bins contain 9/7/19/25/16/12 records,
whereas cached counts give 9/7/19/25/15/12. The figure caption instead lists
9/7/19/25/15/13. In the 8–10-hour bin, cached force/geometry means omit row 77,
but the cached age mean includes it. That row is retained in this diagnostic;
no exclusion rationale is invented. These mismatches do not affect the
unbinned calculation but preclude treating the cached summaries as its source.

Searching anywhere in the IDs identifies fourteen distinct `DPA` groups;
nineteen records place this tag after an `8c` prefix. The paper reports thirteen
experiments. Group provenance and parent-embryo relationships remain unresolved,
so the fourteen groups are not claimed as independent experimental replicates.
Two groups contain one record each. The 88 doublets are not 88 embryo histories.

An independent raw-XML/scalar-loop implementation checks geometry identities,
counts, all held-group coefficients and errors, and every predicted endpoint.
Archived-input replay gives identical scientific outputs. A preliminary audit
used the mean of group RMSEs; the final comparison explicitly uses the square
root of the mean group MSE, as specified in the protocol. These metrics differ
when group errors differ. The preliminary diagnostic is not used for reporting.

## Decision and next input

**Physical contact/medium closure remains unqualified.** The data distinguish
static interfacial balance from destructive contact strength; neither identifies
the dry proxy's stiffness or a wet-contact formation/separation law. Measured
separation force is the midpoint of a pressure bracket after unsuccessful pulls.
The workbook omits pipette radii and pressure bounds, so those uncertainties
cannot be recovered from the exported endpoints alone. It also lacks a
loading-rate series, force–displacement histories and film-thickness observations.

Close this diagnostic. Before fitting a dynamic law, obtain the pressure brackets
and sample mapping, and select a separate loading/separation protocol for
evaluation. The [minimum input contract](contact_physics.md#minimum-input-contract)
states the needed measurements and what each can constrain. Do not select a
new adhesion potential from these fits alone. No revised 3D integration or
shape claim follows; the earlier moving-material and contact-extraction failures
remain open.

## Follow-up: can the missing inputs be recovered publicly?

The source-recovery check compares every table ID with the refreshed deposited
inventory and inspects bounded TIFF prefixes. The live inventory matches the
archived one. All **88 bounded file requests succeed**, receiving 5,505,024 bytes
in the completed prefix pass instead of downloading the 41.7-GB F2 movie
collection. All four DPA17
objects are confirmed empty by the file server, rather than merely listed with
zero sizes. The remaining 84 nonempty objects have thirteen distinct DPA tags.
This numerical coincidence does not establish why fourteen tags occur in the
table or justify excluding the DPA17 force measurements.

Conservative filename matching resolves 53/88 table records: 52 exact names and
one outer-whitespace correction. Four matched movies are empty, leaving 49
records with a conservatively matched nonempty movie. Thirty-five ID mappings
remain unresolved. Candidate naming repairs are preserved separately and are
not accepted as a crosswalk; no parent-embryo mapping is recovered.

First-directory/ImageJ metadata decode succeeds for 83 movies. One nonempty
TIFF has metadata outside the 64-KiB prefix and remains unresolved; four are
empty in that pass. A separately receipted **8,724-byte** follow-up reads the
outlier's first directory and native MetaMorph XML description. Its 49 fields
also lack pressure-keyword hits. Thus first-page text is examined for all 84
nonempty objects. This does not establish absence from images, later
directories, other private tags, original acquisitions or laboratory logs.
Among the ImageJ objects, 78 retain both native and current spatial calibrations:
six agree, 61 differ by a factor of about 1.588 and eleven by about 1.113.
These may reflect export/resampling history; neither scale is declared wrong
or silently selected for physical pipette measurements.

One WT example's **pressure bracket** is recoverable from supplementary Movie
2's caption: the last failed probing pressure is 380 Pa and separation occurs
at 430 Pa. Its table ID and probing-pipette radius remain unknown, so its
**force bracket is not recovered**. No pressure is inferred by inverting an
F2 force. All described separation examples use the same 60-micrometre/second
pulling speed; a different mechanical-protocol evaluation is not established.

The bounded recovery search is now closed. A
[local data-request draft](contact_physics_data_request.md) and an 88-record
JSON template identify the needed inputs. No request has been sent. Obtain
original measurement/provenance records or a genuinely new data source before
repeating this search, fitting a dynamic contact law or opening another
mechanical parameter sweep.

## Evidence

Runner: `benchmarks/contact_physics.py`; pinned inputs and analysis policy:
`benchmarks/contact_physics_config.json`. Original XLSX files are unchanged.
Results, source snapshots, independent audit and reproducible input copies:

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/contact-physics-inputs-v1/`.

Primary human data: [Firmin et al.](https://doi.org/10.1038/s41586-024-07351-x),
source Fig. 1–3 and Extended Data Fig. 1–4. The recovery analysis uses Extended
Data Fig. 4b/d. Mouse rupture records are `F2.xlsx`, `Sheet1!A2:I89`; ID,
time, diameter and force are columns A/B/C/G. The original figure-caption and
methods context is preserved with the data receipt.

Follow-up source-recovery runner: `benchmarks/contact_physics_provenance.py`.
Bounded prefixes, HTTP receipts, exact-match/unknown mappings, unmapped Movie 2
caption record, measurement template and independent checks are saved under
data4 `output/benchmarks/contact-physics-provenance-v1/`. The scope is metadata
recovery, not a new mechanical simulation or biological prediction.
