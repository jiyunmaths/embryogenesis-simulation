"""Synthetic accounting fixtures: population retention is not cell memory."""
import copy
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.progenitor_formation import classify

CFG=json.loads((Path(__file__).parents[1]/'docs/progenitor_formation_protocol.json').read_text())


def fixture():
    shape=(2,4,3,3,3,24,16,2)
    gn=np.broadcast_to(np.array(CFG['initial_cell'])[:2],shape).copy()
    return dict(window_GN=gn)


def opposing():
    return np.array([[.01,1.8]]*8+[[2.1,.01]]*8)


def test_pattern_retention_can_coexist_with_complete_cell_switching():
    d=fixture()
    for ri in range(2):
        d['window_GN'][ri,1:3,2,2,0,:6]=opposing()
        d['window_GN'][ri,3,2,2,0,:6]=opposing()[::-1]
    result,counts,codes=classify(CFG,d)
    row=next(r for r in result['rows'] if r['amplitude']==.75 and r['omega']==100 and r['context']=='shared')
    assert row['steps'][0]['retained_count']==6
    assert row['steps'][0]['resolved_condition']
    transitions=np.array(row['steps'][0]['transitions_100_to_200'])
    assert transitions[:6,0,1].tolist()==[8]*6
    assert transitions[:6,1,0].tolist()==[8]*6
    assert transitions[:6,0,0].sum()+transitions[:6,1,1].sum()==0


def test_delayed_formation_during_chase_is_not_called_retention():
    d=fixture();d['window_GN'][:,2:,2,2,0,:6]=opposing()
    result,counts,codes=classify(CFG,d)
    row=next(r for r in result['rows'] if r['amplitude']==.75 and r['omega']==100 and r['context']=='shared')
    assert row['steps'][0]['retained_count']==0
    assert row['steps'][0]['opposing_counts']==[0,0,6,6]


def test_threshold_disagreement_is_visible_between_resolutions():
    d=fixture();d['window_GN'][0,1:,2,2,0,:6]=opposing();d['window_GN'][1,1:,2,2,0,:5]=opposing()
    result,_,_=classify(CFG,d)
    row=next(r for r in result['rows'] if r['amplitude']==.75 and r['omega']==100 and r['context']=='shared')
    assert [s['resolved_condition'] for s in row['steps']]==[True,False]
    contrast=result['contrasts']['a2/noise2/shared/noise_vs_off']
    assert contrast[0]['resolved'] and not contrast[1]['resolved']
