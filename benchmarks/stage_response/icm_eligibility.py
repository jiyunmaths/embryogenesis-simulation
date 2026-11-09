"""Validate annotation provenance declarations; does not classify cell images."""


def assess_annotation(event, annotation):
    reasons=[]
    for key in ['embryo','recording','mother_id']:
        if annotation.get(key)!=event[key]:reasons.append('wrong_'+key)
    frame=event['forecast_frame']
    at=annotation.get('annotation_frame');latest=annotation.get('latest_image_frame_used')
    if type(at) is not int or at!=frame:reasons.append('not_current_frame')
    if type(latest) is not int or latest!=frame:
        reasons.append('image_window_not_ending_at_forecast')
    if annotation.get('label_origin')!='direct_current_frame_image':reasons.append('unqualified_label_origin')
    if annotation.get('compartment') not in ['ICM','TE']:reasons.append('unknown_compartment')
    if annotation.get('identity_crosswalk_verified') is not True:reasons.append('unverified_identity_crosswalk')
    if annotation.get('biological_review_passed') is not True:reasons.append('missing_biological_review')
    for key in ['evidence_source','reviewer']:
        if not isinstance(annotation.get(key),str) or not annotation[key].strip():reasons.append('missing_'+key)
    qualified=not reasons
    return dict(provenance_qualified=qualified,eligible_for_icm_model=qualified and annotation['compartment']=='ICM',reasons=reasons)


def blank_annotation(event):
    return dict(**event,compartment='unknown',annotation_frame=None,latest_image_frame_used=None,
        label_origin=None,identity_crosswalk_verified=False,biological_review_passed=False,evidence_source='',reviewer='')
