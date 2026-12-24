import json
from pathlib import Path
import numpy as np
from embryo.moving_identity_bridge import IdentityContactCoupler
from embryo.spatial_ligand import SpatialLigandCircuit
from benchmarks.stage_response.moving_identity_bridge_audit import literal_rhs, readout, trajectory_links, paired_reconstruction
from benchmarks.stage_response.identity_next_audit import Checks, compare_report


def setup():
    cfg=json.loads(Path('docs/moving_identity_bridge_protocol.json').read_text())
    V=np.array([.8,1.,1.3,.9,.4]);rng=np.random.default_rng(4271)
    X=rng.uniform(.01,.7,(4,4))*np.array([2.202,1.856,5.6,1.])
    Q=V*np.array([.04,.06,.08,.05,.07]);z=np.r_[X.ravel(),Q,rng.uniform(1,3,34)]
    g=rng.uniform(0,.5,(5,5));g=(g+g.T)/2;g[np.diag_indices(5)]=0
    c=IdentityContactCoupler.__new__(IdentityContactCoupler);c.n_cells=4
    c.chemistry=SpatialLigandCircuit(cfg['parameters'],cfg['ligand_parameters'],V,4,initial_ligand_amounts=Q)
    return cfg,V,z,g,c


def test_literal_55_rates_cover_physics_gene_counters_and_quadratures():
    cfg,V,z,g,c=setup()
    np.testing.assert_allclose(literal_rhs(cfg,z,V,g),c.augmented_identity_rhs(0,z,g),rtol=0,atol=2e-14)


def test_literal_complex_step_all_jacobian_columns():
    cfg,V,z,g,c=setup();actual=c.augmented_identity_jacobian(0,z,g)
    for i in range(55):
        p=z.astype(complex);p[i]+=1e-25j
        numeric=literal_rhs(cfg,p,V,g).imag/1e-25
        np.testing.assert_allclose(numeric,actual[:,i],rtol=0,atol=2e-12)


def test_literal_transport_is_amount_conservative_with_unequal_capacities():
    cfg,V,z,g,_=setup();transport=literal_rhs(cfg,z,V,g)[16:21]-literal_rhs(cfg,z,V,np.zeros((5,5)))[16:21]
    assert abs(transport.sum())<1e-15
    assert not np.isclose(transport[0],0)


def test_regeneration_uses_increment_after_inherited_counter_and_rejects_count_tamper():
    cfg,_,z,_,_=setup();codes=np.array([1,0,1,0]);X=np.array([[2.,.01,1.,.2],[.01,1.8,1.,.2]]*2)
    data={'sample_times':np.array([80.,90.,100.]),'source_codes':codes,
          'initial_gene_amounts':np.ones((4,3)), 'initial_budgets':np.full(34,1000.)}
    values=np.tile(z,(3,1));values[:,47:55]=(data['sample_times'][:,None]*X[:,:2].ravel())
    values[:,23:35]=1000+11.;data['sample_states']=values
    result=readout(cfg,data);assert result['all_four_retained_regenerated']
    assert result['opposite_late_count']==0
    values[:,23:35]=1000+9.;lost=readout(cfg,data)
    assert not lost['all_four_retained_regenerated'] and all(lost['retained'])
    fake=dict(result,opposite_late_count=1);check=Checks();compare_report(fake,result,check)
    failures=[r for r in check.rows if not r['passed']]
    assert len(failures)==1 and failures[0]['name']=='reported/opposite_late_count'


def linked_trajectory_fixture():
    cfg=json.loads(Path('docs/moving_identity_bridge_protocol.json').read_text())
    times=np.array([0.,50.,100.]);states=np.arange(55)[None,:]+times[:,None]*.01
    internal_times=np.array([0.,25.,50.,50.,75.,100.])
    internal=np.arange(55)[None,:]+internal_times[:,None]*.01
    data=dict(macro_tau=times,mechanical_times=cfg['clock_factor']*times,
        macro_sites=np.tile(cfg['model']['sites'],(3,1,1)),macro_polarity=np.zeros((3,4,3)),
        macro_chemicals=states[:,:21].copy(),macro_budgets=states[:,21:].copy(),
        initial_physical=states[0,:21].copy(),initial_budgets=states[0,21:].copy(),
        accepted_dt=np.array([.1,.1]),internal_macro_index=np.array([0,0,0,1,1,1]),
        internal_tau=internal_times,internal_state=internal,reference_internal_tau=times.copy(),
        reference_internal_state=states.copy(),sample_times=times.copy(),sample_states=states.copy(),
        jacobian_times=times.copy(),jacobian_probe_states=states.copy())
    return cfg,data


def test_material_state_interval_clock_and_probe_links_reject_independent_tampers():
    from copy import deepcopy
    cfg,data=linked_trajectory_fixture();checks=Checks();trajectory_links(cfg,data,checks,'fixture')
    assert checks.passed
    for field,index in [('macro_chemicals',(1,0)),('macro_budgets',(1,0)),
                        ('accepted_dt',0),('macro_sites',(0,0,0)),
                        ('macro_polarity',(0,0,0)),('jacobian_probe_states',(1,0)),
                        ('internal_state',(3,0)),('internal_macro_index',2)]:
        changed=deepcopy(data);changed[field][index]+=1 if field=='internal_macro_index' else .01
        check=Checks();trajectory_links(cfg,changed,check,'fixture')
        assert not check.passed,field


def test_paired_effects_are_reconstructed_and_classification_tamper_is_rejected(tmp_path):
    from copy import deepcopy
    from benchmarks.stage_response import moving_identity_bridge as producer
    cfg=json.loads(Path('docs/moving_identity_bridge_protocol.json').read_text());rows=[];reports=[];arrays={}
    for task in producer.tasks(cfg):
        amount={'off':.2,'cgca':.3,'full':.5,'full_fixed_contacts':.4}[task['arm']]
        observation=dict(GN_windows=(np.full((2,4,2),amount)*[2.202,1.856]).tolist(),codes=[[1,0,1,0]]*2)
        row=dict(task,file=task['key']+'.npz',observations=observation);rows.append(row)
        reports.append(dict(task,**observation));arrays[row['key']]=dict(sample_states=np.ones((3,55)),physical_upper=np.ones(21))
        np.savez(tmp_path/row['file'],**arrays[row['key']])
    actual=producer.paired_assessment(cfg,tmp_path,rows)
    expected=paired_reconstruction(cfg,rows,reports,lambda row:arrays[row['key']])
    check=Checks();compare_report(actual,expected,check);assert check.passed
    assert all(effect['resolved'] for effect in expected['effects'])
    false=deepcopy(actual);false['effects'][0]['resolved']=False
    check=Checks();compare_report(false,expected,check);assert not check.passed
    for field in ('maximum_normalized_GN_effect','numerical_alternative_spread'):
        false=deepcopy(actual);false['effects'][0][field]+=.1
        check=Checks();compare_report(false,expected,check);assert not check.passed
    changed=deepcopy(reports);changed[0]['codes'][0][0]=3
    disagreement=paired_reconstruction(cfg,rows,changed,lambda row:arrays[row['key']])
    assert not disagreement['checks'][-1]['passed'] and disagreement['band_disagreements']==['off']


def test_independent_geometry_checks_registered_capacity_and_global_work(monkeypatch):
    from types import SimpleNamespace
    from benchmarks.stage_response import moving_identity_bridge_audit as reader
    cfg,data=linked_trajectory_fixture();model=cfg['model'];n=len(model['sites'])
    data.update(macro_weights=np.zeros((3,n)),macro_areas=np.zeros((3,n,n)),
                geometric_target_volumes=np.ones(n),gradient=np.zeros((2,n,3)))
    energies=dict(energy_before=0.,energy_after_mechanics=0.,energy_after_chemistry=1.,
                  energy_after_polarity=1.03,work_chemistry=1.,work_polarity=0.,work_total=1.)
    for name in energies:
        if name!='work_total':data[name]=np.repeat(energies[name],2)
    data['dissipation_prediction']=np.zeros(2);data['energy_accounting_defect']=np.repeat(.03,2)
    geometry=SimpleNamespace(geometry=lambda sites,weights,model:dict(areas=np.zeros((n,n)),volumes=np.ones(n)),
        tangent_gradient=lambda *args,**kwargs:(np.zeros((n,3)),None))
    work=SimpleNamespace(polarity_target=lambda geo:np.zeros((4,3)),relax_polarity=lambda *args:np.zeros((4,3)),
        material_work=lambda *args:energies,local_energy_guard=lambda *args:dict(accepted=True),
        energy_terms=lambda *args:dict(total=0.))
    monkeypatch.setattr(reader,'_reader',lambda path,name:geometry if 'geometry' in name else work)
    check=Checks();reader.geometry_work(cfg,data,dict(key='fixture',arm='off',level=0),check)
    failed=[r['name'] for r in check.rows if not r['passed']]
    assert failed==['fixture/global_work_budget']
    assert any(r['name']=='fixture/macro2/independent_force' for r in check.rows)
    data['geometric_target_volumes']*=2
    check=Checks();reader.geometry_work(cfg,data,dict(key='fixture',arm='off',level=0),check)
    assert any(r['name']=='fixture/registered_target_volumes' and not r['passed'] for r in check.rows)
