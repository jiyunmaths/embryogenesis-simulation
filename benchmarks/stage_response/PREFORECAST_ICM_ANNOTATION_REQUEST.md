# Preforecast compartment annotation: concrete data specification

Prepared for a possible data request or local image annotation. **Not sent.**
Purpose: predict reporter change from a mother's predivision state within the
ICM, without selecting cells by eventual ICM contribution or eventual EPI/PrE fate.

The [public availability search](ICM_PUBLIC_DATA_SEARCH.md) found no verified
matching download. A [local email draft](ICM_DATA_REQUEST_EMAIL.txt) and complete
request packet are prepared. The draft needs the sender's name and affiliation;
it has not been created in an email application or sent.

## Requested development recordings only

- `NG-2_graph_signal_t1_t202.mat`
- `NG-4_graph_signal_t1_t160.mat`
- `NG-5_graph_signal_t1_t176.mat`
- `NG-7_graph_signal_t1_t136.mat`

The exact 201 candidate mother node IDs and forecast frames are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/icm-eligibility-audit-v1/annotation_worklist.json`.
This file is a blank worklist. Keep it unchanged and create a separate annotated
copy with an evidence manifest. NG-1/3, NG-6, NGS and MEKi recordings are not part
of this request.

Preferred input: an existing compartment annotation table linked to these exact
recordings and nodes, with the frame at which position was assessed and the
latest image frame used. If unavailable, request the relevant 3D image stacks
and segmentation-to-node mapping needed to assess position at the specified
frames. Include the context needed to identify the embryo boundary/cavity and
inside/outside location, not isolated nuclear crops alone. Request calibration,
voxel spacing, coordinate conventions and channel identities. Existing nuclear
centroids alone do not establish contact with the exterior.

Ask whether annotation used later images, descendant locations, terminal fate
labels, or future-normalized reporter values. If so, preserve that provenance
and do not reuse those calls as preforecast measurements. A label's assigned
frame and the latest frame inspected are distinct facts.

## Annotation instructions

1. Present only information at or before each specified forecast frame; hide
   future trajectories, daughter outcomes and terminal labels. Annotate the
   mother at the forecast frame, not a later daughter.
2. Record `ICM`, `TE`, or `unknown`; allow uncertainty at early or ambiguous
   stages. Use a documented anatomical rule, preferably independent of the
   reporter values being predicted. Record any reporter channel used.
3. Verify each image object's identity against the supplied recording/node ID.
   Retain evidence filenames and hashes, annotator identity and review notes.
   Do not infer node identity from a similar-looking stack name.
4. Keep direct observations separate from inherited, interpolated or inferred
   calls. Do not back-propagate terminal ICM labels.
5. Review ambiguous calls independently where feasible, preserving disagreements.
   The Python helper checks declared provenance, not biological correctness.

Required fields are present in the worklist: `embryo`, `recording`, `mother_id`,
`forecast_frame`, `compartment`, `annotation_frame`, `latest_image_frame_used`,
`label_origin`, `identity_crosswalk_verified`, `biological_review_passed`,
`evidence_source`, and `reviewer`. Use `direct_current_frame_image` only for a
supported direct observation. Additional notes may describe uncertainty and
channels inspected. Do not convert unknown calls into TE.

Before scoring, freeze the cohort rule and annotation provenance review, then
evaluate the mechanistic candidate and constant baseline on the identical set.
The original 201-event cohort and its published errors stay unchanged. Full
ligand-state and fluorescence-scale initialization remain separate requirements.
