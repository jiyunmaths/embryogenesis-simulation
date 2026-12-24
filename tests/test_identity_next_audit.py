import json
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import identity_next_audit as audit
from embryo import growing_identity_challenge as held


def cfg():
    return json.loads(Path('docs/identity_next_protocol.json').read_text())


@pytest.mark.parametrize('context',['shared','local'])
def test_independent_augmented_rates_cover_physical_and_counters(context):
    c=cfg();V=np.array([.2,.3,.5]);x=np.array([[.8,.9,2.,.2],[1.5,.2,3.,.4],[.1,1.7,1.,.1]])
    y,meta=held.initialize(x,np.array([.03,.07,.09]),V)
    equation=held.Equations(c,meta,context)
    independent=audit.independent_rhs(c,y,V,context,y[12:15])
    np.testing.assert_allclose(independent,equation.rhs(0,y),rtol=0,atol=2e-15)
    flow,_=audit.independent_flow(c,y,V,context)
    assert abs(V@flow)<1e-15


def test_independent_birth_map_keeps_concentrations_and_partitions_amounts():
    c=cfg();V=np.array([.2,.3,.5]);x=np.array([[.8,.9,2.,.2],[1.5,.2,3.,.4],[.1,1.7,1.,.1]])
    y,meta=held.initialize(x,np.array([.03,.07,.09]),V)
    y[21:]=np.arange(len(y)-21)*.003
    expected,capacities=audit.independently_divide(y,V)
    actual,children=held.divide_concentrations(c,y,meta)
    np.testing.assert_array_equal(actual,expected)
    np.testing.assert_array_equal(children['capacities'],capacities)
    np.testing.assert_array_equal(actual[:24].reshape(6,4),np.repeat(x,2,axis=0))


def test_profile_tags_do_not_confuse_coexpression_with_new_identity():
    c=cfg();B,_=audit.physical_scales(c,1)
    values=np.array([[.9,.05],[.05,.9],[.3,.3],[.2,.2]])*B[:2]
    assert list(audit.profile_tags(c,values))==['G','N','C','Other']


def test_check_collection_rejects_altered_exact_counts_and_nonfinite_values():
    good=audit.Checks();good.equal('count',24,24);assert good.passed
    good.equal('tampered_count',23,24);assert not good.passed
    bad=audit.Checks();bad.bound('nan',float('nan'),1);assert not bad.passed


def _fake_observation_case(kind):
    c=cfg();B,_=audit.physical_scales(c,1)
    x=np.array([[.02,1.7,1.,.1]]) if kind=='N' else np.array([[2.,.05,4.,.4]])
    case={'target_parent':np.array(0)}
    for wi in range(3):
        p=f'w{wi}_';z=np.zeros(16);z[:4]=x[0];z[7:10]=(30+25*wi)*x[0,:3]
        case[p+'capacities']=np.array([1.]);case[p+'GN']=x[:,:2].copy()
        case[p+'GNRE']=x.copy();case[p+'state']=z;case[p+'target']=np.array([True])
        case[p+'parent_index']=np.array([0])
        for time in (100,125,150,200,225):
            case[p+f'marker_amount{time}']=x[:,:3].copy()
            case[p+f'production_origin{time}']=np.zeros((1,3))
    return case


def test_reconstructed_replay_requires_both_regenerated_opposite_states():
    row=dict(context='local',source_clock=0,pi=0,solver='Radau',donor_origin='sham')
    G=_fake_observation_case('G');N=_fake_observation_case('N')
    result=audit.reconstruct_replay(cfg(),row,G,N)
    assert result['conditional_memory']
    assert result['G_retention']['minimum_production_ratio']==30.
    N['w1_state'][8]=.1
    assert not audit.reconstruct_replay(cfg(),row,G,N)['conditional_memory']


def test_reconstructed_reverse_does_not_count_an_unstable_sham_as_instruction():
    row=dict(context='local',source_clock=0,pi=0,solver='Radau')
    sham=_fake_observation_case('N');pulse=_fake_observation_case('G')
    result=audit.reconstruct_reverse(cfg(),row,sham,pulse)
    assert result['effective_instruction'] and result['persistent_G']
    sham['w0_GN']=pulse['w0_GN'].copy()
    result=audit.reconstruct_reverse(cfg(),row,sham,pulse)
    assert not result['effective_instruction']
    assert not result['persistent_G']


def test_recursive_count_reconstruction_rejects_each_panel_false_count():
    expected={'grouped':[{'panel':panel,'qualified_count':24} for panel in ('replay','inheritance','reverse')]}
    for which in range(3):
        actual=json.loads(json.dumps(expected));actual['grouped'][which]['qualified_count']-=1
        checks=audit.Checks();audit.compare_report(actual,expected,checks)
        assert not checks.passed


def test_full1440_path_readout_matrix_reconstructs_and_rejects_two_private_counts():
    c=cfg();rows=[]
    for context in c['contexts']:
      for clock in c['source_clocks']:
       for pi in c['preparations']:
        for solver in c['solvers']:
         base=dict(context=context,source_clock=clock,pi=pi,solver=solver)
         for receiver in c['replay']['receiver_states']:
          for donor in c['replay']['donor_states']:
           rows.append(dict(base,panel='replay',receiver_origin=receiver,donor_origin=donor))
         if pi in c['inheritance']['preparations']:
          for origin in c['inheritance']['origins']:
           for arm in c['inheritance']['arms']:
            rows.append(dict(base,panel='inheritance',origin=origin,arm=arm))
         for cue in c['reverse']['cues']:
          rows.append(dict(base,panel='reverse',cue=cue))
    assert len(rows)==1440
    cases={kind:_fake_observation_case(kind) for kind in ('G','N')}
    def loader(row):
        if row['panel']=='reverse':kind='G' if row['cue']=='pulse' else 'N'
        else:kind='N' if row.get('receiver_origin',row.get('origin'))=='pulse' else 'G'
        return cases[kind]
    report=audit.reconstruct_report(c,rows,loader)
    assert (len(report['replay_rows']),len(report['inheritance_rows']),len(report['reverse_rows']))==(384,288,192)
    assert report['selected_outcome_disagreements']==[]
    assert all(r['conditional_memory'] for r in report['replay_rows'])
    for panel,field in [('replay','conditional_memory_count'),('reverse','persistent_G_count')]:
        private=json.loads(json.dumps(report))
        item=next(r for r in private['grouped'] if r['panel']==panel)
        item[field]-=1
        checks=audit.Checks();audit.compare_report(private,report,checks)
        assert not checks.passed
