"""Manufactured independent accounting, division and equation checks."""
import copy
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose,assert_array_equal

from benchmarks.stage_response.fresh_identity_audit import (
    balance_residuals,bands,birth_map,bounds,compare,fd_jacobian,
    formation_step,garden_rates,regulator_fluxes,
    audit_formation,
)


def fixture():
    protocol=json.loads((Path(__file__).parents[1]/'docs/fresh_identity_protocol.json').read_text())
    cfg={**protocol['garden'],**{k:protocol[k] for k in ['parameters','ligand_parameters','common_signal']}}
    V=np.array([.45,.55,.45,.55]);x=np.array([[.8,1.4,2.,.2],[.7,1.5,2.1,.21],[.9,1.3,2.2,.22],[1.,1.2,2.3,.23]])
    F=np.array([.05,.06,.07,.08]);y=np.r_[x.ravel(),F,np.zeros(10*len(V))]
    return protocol,cfg,V,y


def test_all_cell_gene_and_ligand_amount_rates_balance_without_a_reservoir():
    _,cfg,V,y=fixture();n=len(V);f=garden_rates(cfg,y,.056,V)
    assert len(f)==15*n
    assert_allclose(V[:,None]*f[:4*n].reshape(n,4)[:,:3]-f[7*n:10*n].reshape(n,3)+f[10*n:13*n].reshape(n,3),0.,atol=4e-16)
    assert_allclose(V*f[4*n:5*n]-f[13*n:14*n]+f[14*n:15*n],0.,atol=1e-17)
    high=garden_rates(cfg,y,.1,V)
    assert_array_equal(high[4*n:5*n],f[4*n:5*n])
    assert_array_equal(high[13*n:],f[13*n:])


def test_two_births_conserve_each_ancestor_and_split_origins_and_cumulative_counters():
    _,cfg,V,y=fixture();n=len(V);x=y[:4*n].reshape(n,4);F=y[4*n:5*n]
    G0=V[:,None]*x[:,:3];F0=V*F
    # Construct nonzero exact histories while preserving every current balance.
    y[7*n:10*n]=np.arange(3*n)/10;y[10*n:13*n]=np.arange(3*n)/10
    y[13*n:14*n]=np.arange(n)/10;y[14*n:15*n]=np.arange(n)/10
    original=y.copy();z,W,g,q=birth_map(y,V,G0,F0,cfg['division_fractions']);z2,W2,g2,q2=birth_map(z,W,g,q,cfg['division_fractions'])
    x2=z2[:16*n].reshape(n,4,4);F2=z2[16*n:20*n].reshape(n,4);v2=W2.reshape(n,4)
    assert_allclose((v2[:,:,None]*x2[:,:,:3]).sum(1),V[:,None]*x[:,:3],atol=2e-16)
    assert_allclose((v2*F2).sum(1),V*F,atol=2e-17)
    assert_array_equal(x2[:,:,3],np.repeat(x[:,None,3],4,axis=1))
    assert_allclose(g2.reshape(n,4,3).sum(1),G0,atol=1e-16)
    assert_allclose(q2.reshape(n,4).sum(1),F0,atol=2e-17)
    for residual in balance_residuals(z2,W2,g2,q2):assert_allclose(residual,0.,atol=1e-15)
    a,A,ga,qa=birth_map(original,V,G0,F0,cfg['division_fractions'],False)
    assert_array_equal(a,original);assert_array_equal(A,V);assert_array_equal(ga,G0);assert_array_equal(qa,F0)


def test_preserves_partition_overshoots_instead_of_clipping_to_normalizers():
    _,cfg,V,y=fixture();n=len(V);y[1]=1.84;G0=V[:,None]*y[:4*n].reshape(n,4)[:,:3];F0=V*y[4*n:5*n]
    z,W,g,q=birth_map(y,V,G0,F0,cfg['division_fractions'])
    assert z[1]==1.84*(.5/.45) and z[1]>1.856
    assert_allclose(balance_residuals(z,W,g,q)[2],0.,atol=1e-15)


def test_independent_garden_rhs_and_sparse_jacobian_match_manufactured_producer():
    from embryo.identity_common_garden import Equations,initialize
    _,cfg,V,y=fixture();state,meta=initialize(y[:16].reshape(4,4),y[16:20],V);eq=Equations(cfg,meta)
    for S in [.056,cfg['common_signal'],.1]:
        f=lambda z:garden_rates(cfg,z,S,V)
        J=np.column_stack([f(state.astype(complex)+1e-20j*np.eye(len(state))[i]).imag/1e-20 for i in range(len(state))])
        assert_allclose(eq.rhs(0.,state,S),f(state),atol=2e-15,rtol=2e-15)
        assert_allclose(eq.jacobian(0.,state,S).toarray(),J,atol=2e-13,rtol=2e-13)


def test_shared_noise_step_projection_and_finite_ligand_budget():
    protocol,cfg,V,y=fixture();f={**protocol['formation'],**{k:protocol[k] for k in ['parameters','ligand_parameters']}}
    x=np.tile(y[:16].reshape(4,4),(2,1,1));F=np.full((2,4),.06);dt=.00125;xi=np.zeros((2,4,3))
    new,fn,raw,P,D=formation_step(f,x,F,dt,xi,False)
    assert_allclose(fn.sum(-1)-F.sum(-1)-P+D,0.,atol=4e-17)
    assert_array_equal(new,raw)
    xi[:,:,0]=-1e5;new,fn,raw,P,D=formation_step(f,x,F,dt,xi,True)
    assert (raw[...,0]<0).all() and (new[...,0]==0).all()
    assert (new>=0).all() and (new[...,3]<=1).all()


def test_all_profiles_and_false_preparation_counts_remain_visible():
    B=bounds(fixture()[1]['parameters'])
    assert_array_equal(bands(np.array([[.9,.04],[.01,.99],[.4,.7],[.1,.2]])*B[:2],B),[1,0,2,3])
    checks=[];compare(lambda n,v,l=0:checks.append((n,v<=l)),'counts',
        dict(unconditional=24,formation=24,other=[1,0]),dict(unconditional=0,formation=24,other=[1,1]))
    assert not dict(checks)['counts/unconditional'];assert not dict(checks)['counts/other/1']


def test_independent_reader_reconstructs_complete_short_formation():
    from embryo.fresh_identity_formation import simulate
    protocol,cfg,V,y=fixture();protocol=copy.deepcopy(protocol)
    f=protocol['formation'];f.update(cells=4,populations=2,duration=.2,noise_stop=.1,
        sample_interval=.01,readout_times=[.1,.15,.2],readout_window=.02,
        batches=[dict(ids=[0,1],noise_seed=1234,bridge_seed=5678)])
    flat={**f,**{k:protocol[k] for k in ['parameters','ligand_parameters','initial_cell']}}
    data=simulate(flat,f['batches'][0]);checks=[]
    audit_formation(protocol,data,lambda n,v,l=0:checks.append((n,float(v),float(l),bool(np.isfinite(v) and v<=l))))
    assert all(ok for _,_,_,ok in checks),[v for v in checks if not v[-1]][:20]


def as_collected(case):
    return dict(windows=[{name[len(f'w{wi}_'):]:value for name,value in case.items()
                          if name.startswith(f'w{wi}_')} for wi in range(4)])


def test_independent_all_cell_observations_match_full_manufactured_cohort(tmp_path):
    from tests.test_fresh_identity_readouts import config,certificate,formation_fixture,save_fake_cases
    from benchmarks.stage_response.fresh_identity_readouts import formation_readouts,extract_initial,garden_readouts
    from benchmarks.stage_response.fresh_identity_audit import clean,formation_observations,expected_initial,garden_observations
    cfg=config();formation=formation_fixture(cfg);p=certificate()
    observed=formation_observations(cfg,formation);reported=formation_readouts(cfg,formation)
    assert clean(observed)==clean(reported)
    initial=expected_initial(cfg,formation,observed)
    assert clean(initial)==clean(extract_initial(cfg,formation))
    save_fake_cases(tmp_path,cfg,initial);collected={}
    for path in (tmp_path/'cases').glob('*.npz'):
        with np.load(path) as data:collected[path.stem]=as_collected(dict(data))
    independent=garden_observations(cfg,initial,collected,p);reported=garden_readouts(cfg,initial,tmp_path,p)
    checks=[];compare(lambda n,v,l=0:checks.append((n,float(v)<=l)),'all-cell',clean(reported),clean(independent),1e-12)
    assert all(ok for _,ok in checks),[name for name,ok in checks if not ok][:10]
    assert independent['strong_flags'].all()
    assert independent['robust_rows'][0]['all_preparations']==2
    # Denominator and missing-formation failure must survive perfect selected families.
    initial['formation_opposing'][:,1]=False
    changed=garden_observations(cfg,initial,collected,p)
    assert changed['robust_rows'][0]['strongest_both_source_count']==1
    assert changed['robust_rows'][0]['all_preparations']==2
    false_report=clean(changed);false_report['robust_rows'][0]['strongest_both_source_count']=2
    failed=[];compare(lambda n,v,l=0:failed.append(n) if v>l else None,'report',false_report,clean(changed),1e-12)
    assert failed==['report/robust_rows/0/strongest_both_source_count']
    # Receiving a nominally opposing dose is insufficient: the unprimed
    # preparation must actually choose the instructed profile.
    initial['formation_opposing'][:]=True
    for solver in cfg['garden']['solvers']:
        key=f'naive-low-undivided-{solver}'
        collected[key]=copy.deepcopy(collected[f'naive-common-undivided-{solver}'])
    failed_instruction=garden_observations(cfg,initial,collected,p)
    assert not failed_instruction['strong_flags'].any()
    assert not any(failed_instruction['naive_instruction'].values())


def test_no_c_or_other_origin_or_failed_daughter_can_be_relabelled_success():
    from tests.test_fresh_identity_readouts import config,certificate,fake_case
    from benchmarks.stage_response.fresh_identity_audit import observe_families
    cfg=config();p=certificate();codes=np.array([1,1,0,0]);case=as_collected(fake_case(cfg,codes,'low','divided'))
    ud=as_collected(fake_case(cfg,codes,'low','undivided'));sham=as_collected(fake_case(cfg,codes,'common','divided'))
    positive=observe_families(cfg,codes,case,ud,sham,p)
    assert positive['inheritance'].all() and positive['effective_displacement'][:2].all()
    case['windows'][2]['GN'][0]=np.asarray(p['root_certificates']['common/N']['state'])[:2]
    bad=observe_families(cfg,codes,case,ud,sham,p)
    assert not bad['band_retention'][0] and not bad['inheritance'][0]
    assert bad['inheritance'][1:].all()
    codes[0]=-1
    bad=observe_families(cfg,codes,case,ud,sham,p)
    assert not bad['eligible'][0] and all(not bad[flag][0] for flag in
        ['band_retention','regenerated_retention','inheritance','return_to_common','root_match','effective_displacement'])
    assert bad['min_marker_production_ratio'][0] is None
    assert sum(bad['all_cell_band_counts'][-1])==16  # All descendants remain visible.


def test_independent_root_certificates_are_bound_to_qualified_saved_sources():
    from benchmarks.stage_response.fresh_identity_audit import audit_references
    cfg=fixture()[0];p=json.loads((Path(__file__).parents[1]/'docs/fresh_identity_precheck.json').read_text())
    checks=[];counts,maxima=audit_references(cfg,p,lambda n,v,l=0:checks.append((n,float(v),float(l),bool(np.isfinite(v) and v<=l))))
    assert all(ok for _,_,_,ok in checks),[v for v in checks if not v[-1]][:20]
    assert counts['intrinsic_memory']>2000 and counts['state_map']>=30
    assert maxima['residual']<cfg['garden_limits']['root_residual']


def test_saved_full_garden_cube_checks_all_cells_and_detects_cancelling_amount_errors(tmp_path):
    from embryo.identity_common_garden import solve_case
    from benchmarks.stage_response.fresh_identity_audit import collect_garden,garden_tasks,garden_config
    cfg=copy.deepcopy(fixture()[0]);cfg['formation'].update(cells=2,populations=1)
    cfg['garden'].update(cells=2,populations=1,input_restore=.2,duration=.4,division_times=[.1,.3],
        segments=[0.,.1,.2,.3,.4],sample_interval=.01,readout_times=[.04,.2,.35,.4],readout_window=.02)
    x=np.array([[.73,1.11,2.1,.21],[1.4,.41,3.2,.35]])
    initial=dict(x=np.stack([x[None],(x*np.array([1.01,.99,1.,1.]))[None]]),F=np.full((2,1,2),.071),capacities=np.ones(2))
    naive=dict(x=np.broadcast_to(np.asarray(cfg['initial_cell']),(1,1,2,4)),F=np.full((1,1,2),cfg['common_signal']),capacities=np.ones(2))
    historical=dict(final_production=np.full((2,2,1),2*(.071-cfg['common_signal'])),final_degradation=np.zeros((2,2,1)))
    (tmp_path/'cases').mkdir()
    for task in garden_tasks(cfg):
        source=naive if task['kind']=='naive' else initial
        case,_=solve_case(garden_config(cfg),source,task['source_clock'],task['pi'],task['context'],task['count'],task['solver'])
        np.savez_compressed(tmp_path/'cases'/(task['key']+'.npz'),**case)
    def checks():
        found=[];out,maxima,records=collect_garden(cfg,initial,historical,tmp_path,
            lambda n,v,l=0:found.append((n,float(v),float(l),bool(np.isfinite(v) and v<=l))))
        return out,maxima,records,found
    out,maxima,records,found=checks()
    assert len(out)==36 and len(records)==36 and len(found)>9000
    assert all(ok for _,_,_,ok in found),[q for q in found if not q[-1]][:10]
    # Equal/opposite errors in sisters must not cancel the per-descendant gate.
    path=tmp_path/'cases/c0-00-common-divided-Radau.npz'
    with np.load(path) as data:case=dict(data)
    n=len(case['phase3_capacities']);case['phase3_state'][-1,7*n]+=.01;case['phase3_state'][-1,7*n+3]-=.01
    np.savez_compressed(path,**case)
    _,maxima,_,found=checks()
    assert maxima['gene_budget']>cfg['garden_limits']['relative_gene_budget']
    assert any('gene_budget' in name and not ok for name,_,_,ok in found)
