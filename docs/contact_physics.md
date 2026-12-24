# Physical contact calibration: source audit and rupture diagnostic

The next physical gate is a contact law with independently tested loading and
release behavior. The existing dry-compliance demonstrator does not provide
adhesion or fluid-film dynamics. Before selecting a replacement, this bounded
CPU analysis checks what the experiments actually identify.

## Static human calibration

Audit all seven publisher source workbooks for
[Firmin et al. (2024)](https://doi.org/10.1038/s41586-024-07351-x).
Reproduce the existing last-shared-session, equal-embryo tension-ratio estimate
from raw rows, checking their published session summaries. For two identical,
quasi-static cells, the effective interfacial model is

$$
E=\gamma_{cm}(A_{1f}+A_{2f})+\gamma_{cc}A_{cc},\qquad
\alpha=\frac{\gamma_{cc}}{2\gamma_{cm}}=\cos(\theta/2).
$$

Here the free areas are counted once per cell, while the shared contact area is
counted once. Replacing two free surfaces by a contact gives the effective
contrast

$$
W_{\rm eff}=2\gamma_{cm}-\gamma_{cc},\qquad
\frac{W_{\rm eff}}{2\gamma_{cm}}=1-\alpha.
$$

This is a work-like interfacial preference under the reduced quasi-static
model. Active cortices are not a passive thermodynamic adhesion assay. For
example, writing contact tension as the sum of two cortical contributions minus
a molecular adhesion contribution leaves many decompositions with the same
measured net tension. These observations cannot separate those contributions.
Absolute tensions are present in the workbooks; the existing prototype uses
their ratio and has no fitted absolute energy or mobility scale. Angle agreement
from a ratio inferred partly through geometric balance remains calibration.

Audit the raw contact angles and cached means/counts for the six ML7 and six
EDTA embryos in Extended Data Fig. 4. Keep these serial control/drug/three-hour
recovery samples distinct from force-unloading curves. Their embryo IDs overlap
the main Fig. 2 intervention cohorts, but their individual contacts cannot be
joined. Recovery outcomes have been inspected during this source audit and are
not an untouched prospective evaluation set.

## Independent mouse rupture observable

[de Plater, Firmin and Maître](https://doi.org/10.1016/j.bpj.2024.03.028)
report destructive separation tests on mouse doublets. The
[deposited data](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD1057)
include `dePlaterF2/F2.xlsx`, with paired contact size and separation force.
Keep these mouse measurements separate from the human calibration.

The measured contact length L is a **diameter**: check the exported identities
`perimeter = pi*L`, `area = pi*(L/2)^2`, and `rupture tension = 2*force/L`.
Retain all literal raw force rows, including records without separation duration.
Record cached-summary count inconsistencies explicitly rather than silently
choosing exclusions. Do not count successive unsuccessful pulls as independent
rupture observations.

Compare exactly three one-coefficient relations, without an intercept:

$$
F_s=b,\qquad F_s=\tau R_c,\qquad F_s=\sigma\pi R_c^2,
\qquad R_c=L/2.
$$

The constant relation is the geometry-free reference. Radius and area relations
test alternative empirical size dependencies. Their coefficients have units
nN, nN/micrometre and nN/micrometre squared, respectively. None is equated to
the human contact tension or to molecular adhesion energy.

Extract a source-ID group by searching for `DPA` followed by digits anywhere in
each doublet ID. Hold one entire group out in each fold. In training, each group
has total weight one, so a record has weight `1/group_size`. For feature x,
fit `coefficient = sum(w*x*F)/sum(w*x*x)`. Report the mean of the held-group
MAEs and the square root of the mean of held-group MSEs. Report every fold and
prediction. A second coefficient fitted on all rows is descriptive only.

These are source-ID groups, not verified independent embryos or batches. The
published experiment count and the number of ID groups must be reconciled
before stronger independence claims. Model forms were motivated by an already
read paper, so this is a **retrospective sensitivity diagnostic**. No biological
success threshold or formal model-selection claim is introduced. Similar
correlations or a lower error alone cannot identify the molecular mechanism.

## Physical decision and stopping rule

Report three separate outcomes: reproducibility of source calculations,
empirical geometry-to-force predictability, and physical closure identifiability.
Do not turn an accurate data calculation into a passed contact/medium model.
The source force is the midpoint of a pressure bracket,
`Fs = pi*Rp^2*(P_previous + P_separation)/2`. The analysis workbook lacks those
pressure endpoints and pipette radii, so bracket uncertainty cannot be
reconstructed from this table alone. Pulling conditions can affect this endpoint.

A complete dynamic closure still requires mechanical forcing and geometry
through time, a constitutive law for active surfaces and adhesive separation,
and an explicit decision about extracellular medium/film behavior. A net
interfacial preference does not predict whether a fluid film ruptures.
The available measurements do not identify film drainage, interaction range,
viscosity, mobility, or a loading-rate-dependent detachment law.

Close this input/scaling diagnostic after one comparison. Next obtain the
pressure-bracket and sample-provenance records, freeze the model and group split,
and test a distinct loading or separation protocol excluded from fitting. If
those inputs cannot be obtained, keep the missing quantities unresolved. Do not
add arbitrary adhesion parameters or launch another mechanical parameter sweep.
Existing moving-material and field-to-contact failures remain open.

## Minimum input contract

For each doublet, retain species, genotype, developmental age, parent embryo,
experimental batch, original image ID and all exclusion reasons. Reconcile the
fourteen `DPA` tags with the published thirteen experiments before assigning
independent statistical units. Do not use a source-ID tag as a verified embryo.

For a destructive endpoint, provide pipette radius with measurement uncertainty,
the last unsuccessful and first successful suction-pressure magnitudes, pull
speed, force/pressure units, and a contact-size image immediately before each
pull. These recover the observed force bracket and define the tested rate and
loading history; they do not by themselves identify a whole cohesive law.

For a dynamic law, provide synchronized force or pressure and displacement,
contact geometry and cell-size trajectories during controlled loading and
release, with independent repeat doublets or embryos. At least one forcing
protocol or rate must be reserved before fitting. State the observation-error
model and the prediction metric before evaluating it. Do not use endpoint
contact angles inferred from fitted tension ratios as an independent target.

If the mechanism includes a fluid layer, supply measured medium/film geometry
or an independently justified drainage/rupture assumption, together with the
needed fluid properties and boundary conditions. Until then, keep material
contact, adhesive junction formation and extracellular transport distinct.

## Reproduction

The pinned input locations, URLs and hashes are in
`benchmarks/contact_physics_config.json`. Source workbooks are read without
executing formulas and copied unchanged with the result. No solver is imported.

```bash
python benchmarks/contact_physics.py \
  --config benchmarks/contact_physics_config.json --output /path/to/new-output
```

For an archived rerun, supply `--input-root /path/to/previous-output/inputs`.
No developmental simulation, chemistry or production mechanics is changed.

## Bounded recovery of the missing measurement inputs

The follow-up `benchmarks/contact_physics_provenance.py` checks the deposited
F2 microscopy inventory against the literal table IDs. It accepts only exact
basenames or trimming of surrounding whitespace. Typo repairs, reordered ID
components, `drop`/`dr` substitutions and conflicting notes remain unverified
crosswalk candidates. A filename match alone does not establish parent embryo.

The online step requests only bytes 0–65535 of each listed F2 TIFF, with four
workers and a twelve-second per-request timeout. It rejects a non-range response
without consuming its body, except an explicitly empty object. It preserves the
HTTP range/size receipt and hashes the **partial prefix**, not the whole movie.
The direct file host is the one observed in BioStudies redirects. A first attempt
through the redirecting service was stopped and replaced with direct requests.
No full nonempty TIFF is downloaded.

The offline step reads the first classic-TIFF directory and only the ImageJ
metadata blocks contained inside that prefix. It checks block lengths and
extracts description, Info, labels, properties and resolution rationals.
Pressure-keyword searches are leads rather than complete semantic annotations.
Absence of a hit cannot establish absence from other directories, private tags,
pixels, visible annotations, original acquisition files or laboratory records.
Unparsed metadata remains unresolved. Current exported pixel calibration and
retained native acquisition calibration are reported separately; differing
values may reflect resampling and are not silently reconciled.

One native TIFF places its first directory at byte 5,606,408, outside the prefix.
A separately receipted follow-up reads only that 4,096-byte directory range and
its 4,628-byte XML description, with a 16-KiB per-request bound. This resolves
the first-page metadata without reading the intervening image. Its 49 XML fields
contain no pressure-keyword hit. Keep this 8,724-byte follow-up separate from
the original prefix-cap accounting; later frames remain unexamined.

The published WT Movie 2 caption supplies probing pressures
230/280/330/380/430 Pa and therefore a final unsuccessful/successful bracket
380–430 Pa. The holding pressure is 400 Pa, pull speed 60 micrometres/second,
and image spacing 0.1 second. This caption does not supply the F2 sample ID or
pipette radius. Retain it as an **unmapped example**, with force bracket unknown.
Do not reconstruct pressure by inverting the reported F2 force, or recover a
radius by fitting the same force; those would not be independent checks.

```bash
python benchmarks/contact_physics_provenance.py fetch \
  --index /path/to/dePlater_Data.json --output /path/to/new-prefix-run --workers 4
python benchmarks/contact_physics_provenance.py analyze \
  --run /path/to/new-prefix-run --source-report /path/to/contact-physics/report.json \
  --output /path/to/new-prefix-run/report.json
```

After this one bounded source-recovery check, close the public inventory/header
search unless a new source appears. A blocked fit requires new measurement
records, not a larger mechanical parameter sweep or an invented error model.
