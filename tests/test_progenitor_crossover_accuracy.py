"""Bounded refinement tests, including missing references and replay integrity."""
import copy
import json
from pathlib import Path
import numpy as np
from benchmarks.stage_response.progenitor_crossover_accuracy import load_references,sha,summarize
from embryo.progenitor_transport_crossover import reference,simulate

CFG=json.loads((Path(__file__).parents[1]/'docs/progenitor_crossover_accuracy_protocol.json').read_text())

def fixture():
    cfg=copy.deepcopy(CFG);cfg.update(populations=2,duration=.2,fine_step=.0025,sample_interval=.02,readout_window=.04,readout_times=[.1,.2])
    cfg['references']['population_ids']=[0,1]
    x=np.broadcast_to([.9603980642291029,1.5007110837952593,2.541108470348332,.21148545980175185],(2,16,4)).copy()
    x[:,:,0]+=.12*np.linspace(-1,1,16);x[:,:,1]-=.15*np.linspace(-1,1,16)
    F=np.full((2,16),cfg['initial_ligand']);counts=np.array([.1,.2])
    initial=dict(x=x,F=F,production=counts.copy(),degradation=counts.copy(),initial_total=F.sum(-1),donor_GN=x[...,:2].copy(),ids=np.arange(2))
    return cfg,initial

def test_refined_coarse_replays_old_fine_bitwise_for_all_fields_and_counters():
    cfg,initial=fixture();oldcfg=copy.deepcopy(cfg);oldcfg['fine_step']*=2
    old=simulate(oldcfg,initial);new=simulate(cfg,initial)
    for name in ['state','ligand','block_GN','window_GN','production','degradation']:
        assert np.array_equal(new[name][1],old[name][0]),name
    assert not np.array_equal(new['state'][0],new['state'][1])

def test_missing_references_are_explicit_failures(tmp_path):
    cfg,_=fixture();cfg['reference_hashes']={}
    refs,failures=load_references(cfg,tmp_path)
    assert not refs and len(failures)==13
    assert failures[0]=='registered_reference_set'

def test_hashed_malformed_reference_is_not_accepted(tmp_path):
    cfg,_=fixture();name='reference-0-shared-BDF.json';p=tmp_path/name
    p.write_text(json.dumps(dict(population_id=0,context='shared',method='BDF',success=True,state=[[0.]],times=[0.])))
    cfg['reference_hashes']={name:sha(p)}
    refs,failures=load_references(cfg,tmp_path)
    assert not refs and any(name+':content'==v for v in failures)

def test_summary_does_not_qualify_missing_references_or_damaged_replay():
    cfg,initial=fixture();data=simulate(cfg,initial);oldcfg=copy.deepcopy(cfg);oldcfg['fine_step']*=2;old=simulate(oldcfg,initial)
    result=summarize(cfg,initial,data,old,{},['missing'])
    assert not result['numerical_pass']
    assert any(c['name']=='reference_coverage_failures' and not c['passed'] for c in result['checks'])
    old['window_GN'][0,0,0,0,0,0]+=1e-10
    result=summarize(cfg,initial,data,old,{},['missing'])
    assert any(c['name']=='old_fine_replay/window_GN' and not c['passed'] for c in result['checks'])

def test_summary_qualifies_short_independent_references_and_retains_old_limits():
    cfg,initial=fixture();data=simulate(cfg,initial);oldcfg=copy.deepcopy(cfg);oldcfg['fine_step']*=2;old=simulate(oldcfg,initial)
    refs={}
    for pi in range(2):
        for context in cfg['contexts']:
            for method in ['BDF','Radau']:
                name=f'reference-{pi}-{context}-{method}.json';refs[name]=reference(cfg,initial,pi,context,method)
    result=summarize(cfg,initial,data,old,refs,[])
    assert result['numerical_pass'],[c for c in result['checks'] if not c['passed']]
    assert result['reference_count']==12
    for name,key in [('full_reference_paths','reference_state'),('reference_GN_windows','reference_window')]:
        assert next(c for c in result['checks'] if c['name']==name)['limit']==CFG['limits'][key]
