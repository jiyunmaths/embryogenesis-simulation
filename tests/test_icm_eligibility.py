from pathlib import Path
import sys
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
from icm_eligibility import assess_annotation,blank_annotation


def fixture():
    e=dict(embryo='NG-2',recording='synthetic',mother_id='040_001',forecast_frame=40)
    a=dict(**e,compartment='ICM',annotation_frame=40,latest_image_frame_used=40,
        label_origin='direct_current_frame_image',identity_crosswalk_verified=True,
        biological_review_passed=True,evidence_source='synthetic evidence',reviewer='synthetic reviewer')
    return e,a


def test_icm_and_te_provenance_distinct_from_eligibility():
    e,a=fixture();assert assess_annotation(e,a)['eligible_for_icm_model']
    a['compartment']='TE';r=assess_annotation(e,a)
    assert r['provenance_qualified'] and not r['eligible_for_icm_model']


@pytest.mark.parametrize('key,value',[
    ('embryo','NG-1'),('recording','other'),('mother_id','040_002'),
    ('annotation_frame',39),('annotation_frame',41),('latest_image_frame_used',100),
    ('label_origin','backpropagated_terminal_ICM'),('label_origin','inherited_from_mother'),
    ('compartment','unknown'),('evidence_source',''),('reviewer',''),
    ('identity_crosswalk_verified',False),('biological_review_passed',False)])
def test_ineligible_provenance(key,value):
    e,a=fixture();a[key]=value;r=assess_annotation(e,a)
    assert not r['provenance_qualified'] and not r['eligible_for_icm_model'] and r['reasons']


def test_blank_is_unknown_not_te():
    e,_=fixture();a=blank_annotation(e)
    assert a['compartment']=='unknown' and not assess_annotation(e,a)['provenance_qualified']
