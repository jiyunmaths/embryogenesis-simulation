"""Manufactured independent endogenous-transport and amount-map checks."""
import copy
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose,assert_array_equal

from benchmarks.stage_response.endogenous_identity_audit import (
    balances,birth_map,bounds,declared_geometry,geometry,initial_state,rates,tasks,
)


def fixture():
    cfg=json.loads((Path(__file__).parents[1]/'docs/endogenous_identity_protocol.json').read_text())
    V=np.array([.45,.55,.45,.55]);ancestor=np.array([0,0,1,1])
    x=np.array([[.8,1.4,2.,.2],[.7,1.5,2.1,.21],[.9,1.3,2.2,.22],[1.,1.2,2.3,.23]])
    F=np.array([.05,.06,.07,.08]);y=np.r_[x.ravel(),F,np.zeros(11*len(V))]
    return cfg,V,ancestor,y


def test_conservative_ring_and_fixed_family_rewiring_preserve_weighted_operator():
    cfg,V,ancestor,y=fixture();a=geometry(V,ancestor,cfg['diffusivity'])
    b=geometry(V,ancestor,cfg['diffusivity'],True,[1,0])
    assert_array_equal(b['order'],[2,3,0,1])
    assert_allclose(a['K'],a['K'].T,atol=0)
    assert_allclose(a['K'].sum(1),0,atol=1e-16)
    assert_allclose(V@a['laplacian'],0,atol=1e-16)
    # A cyclic rotation changes bookkeeping order but not this ring's physics.
    assert_array_equal(a['K'],b['K'])
    c=geometry(np.ones(4),np.arange(4),cfg['diffusivity'],True,[1,3,0,2])
    assert not np.array_equal(c['K'],geometry(np.ones(4),np.arange(4),cfg['diffusivity'])['K'])
    assert np.linalg.eigvalsh(c['K']).min()>-1e-16


def test_shared_flux_is_volume_weighted_and_signed_exchange_is_not_production():
    cfg,V,ancestor,y=fixture();n=len(V);K=geometry(V,ancestor,cfg['diffusivity'])['K']
    for context in ['common','shared','local','rewired']:
        dy=rates(cfg,y,context,V,K)
        assert len(dy)==16*n
        assert_allclose(V[:,None]*dy[:4*n].reshape(n,4)[:,:3]-dy[7*n:10*n].reshape(n,3)+dy[10*n:13*n].reshape(n,3),0,atol=4e-16)
        assert_allclose(V*dy[4*n:5*n]-dy[13*n:14*n]+dy[14*n:15*n]-dy[15*n:16*n],0,atol=2e-17)
        assert abs(dy[15*n:].sum())<1e-17
    s=rates(cfg,y,'shared',V,K);q=s[13*n:14*n]/V
    expected=(V@q)/V.sum()-cfg['ligand_parameters']['kdf']*y[4*n:5*n]
    assert_allclose(s[4*n:5*n],expected,atol=1e-18)
    assert not np.array_equal((V@q)/V.sum(),q.mean())
    assert (s[15*n:]<0).any() and (s[15*n:]>0).any()
    altered=y.copy();altered[4*n:5*n]*=2
    assert_array_equal(rates(cfg,altered,'common',V,K)[:4*n],rates(cfg,y,'common',V,K)[:4*n])
    assert not np.array_equal(rates(cfg,altered,'local',V,K)[:4*n],rates(cfg,y,'local',V,K)[:4*n])


def test_birth_splits_net_exchange_and_origins_without_counter_or_state_reset():
    cfg,V,ancestor,y=fixture();n=len(V);G0=V[:,None]*y[:4*n].reshape(n,4)[:,:3];F0=V*y[4*n:5*n]
    signed=np.array([.1,-.2,.3,-.2]);y[15*n:]=signed;y[13*n:14*n]=np.maximum(-signed,0);y[14*n:15*n]=np.maximum(signed,0)
    assert_allclose(balances(y,V,G0,F0)[3],0,atol=1e-16)
    z,W,g,f=birth_map(y,V,G0,F0,cfg['division_fractions']);z2,W2,g2,f2=birth_map(z,W,g,f,cfg['division_fractions'])
    assert_allclose(z2[60*n:64*n].reshape(n,4).sum(1),signed,atol=6e-17)
    for residual in balances(z2,W2,g2,f2):assert_allclose(residual,0,atol=1e-15)
    # Signed negative exchange remains a valid exact amount history.
    assert (z2[60*n:]<0).any()
    assert_array_equal(g2,.25*np.repeat(G0,4,axis=0))


def test_registered_matrix_includes_all_preparations_and_only_canonical_controls():
    cfg=fixture()[0];plan=tasks(cfg)
    assert len(plan)==784 and len({t['key'] for t in plan})==784
    assert sum(t['naive'] for t in plan)==16
    assert len({t['pi'] for t in plan if not t['naive']})==24
    assert all(sum((t['pi']==p and not t['naive']) for t in plan)==32 for p in range(24))
    assert 5*len(plan)==cfg['maximum_segments']


def test_independent_all_context_rhs_and_full_sparse_jacobian_match_manufactured_kernel():
    from embryo.endogenous_identity import Equations,initialize
    cfg,V,ancestor,y=fixture();cfg=copy.deepcopy(cfg);cfg.update(cells=4,permutation=[1,3,0,2])
    state,meta=initialize(y[:16].reshape(4,4),y[16:20],V)
    for context in cfg['contexts']:
        eq=Equations(cfg,meta,context,80.);K=declared_geometry(cfg,meta,context,80.)['K']
        actual=rates(cfg,state,context,V,K)
        assert_allclose(eq.rhs(80.,state),actual,rtol=2e-15,atol=2e-15)
        independent=np.column_stack([rates(cfg,state.astype(complex)+1e-20j*np.eye(len(state))[i],context,V,K).imag/1e-20 for i in range(len(state))])
        assert_allclose(eq.jacobian(80.,state).toarray(),independent,rtol=2e-12,atol=2e-12)


def as_collected(case):
    return dict(windows=[{name[len(f'w{wi}_'):]:value for name,value in case.items() if name.startswith(f'w{wi}_')} for wi in range(4)],last_entry_state=case['phase4_state'][0],last_capacities=case['phase4_capacities'])


def test_independent_all_family_classification_rejects_false_primary_and_false_challenge_counts(tmp_path):
    from tests.test_endogenous_identity_readouts import config,initial,save_cases
    from benchmarks.stage_response.endogenous_identity_readouts import readouts
    from benchmarks.stage_response.endogenous_identity_audit import observations,clean,compare
    cfg=config();source=initial(cfg);save_cases(tmp_path,cfg);collected={}
    for path in (tmp_path/'cases').glob('*.npz'):
        with np.load(path) as z:collected[path.stem]=as_collected(dict(z))
    independent=observations(cfg,source,collected);producer=readouts(cfg,source,tmp_path)
    checks=[];compare(lambda n,v,l=0:checks.append((n,float(v)<=l)),'reported',clean(producer),clean(independent),1e-12)
    assert all(ok for _,ok in checks),[name for name,ok in checks if not ok][:10]
    assert independent['strong_flags'].all() and independent['rewire_challenge_flags'].all()
    for key,count in [('robust_rows','context_both_source_count'),('rewire_challenge_robust_rows','rewire_challenge_both_source_count')]:
        altered=copy.deepcopy(clean(independent));altered[key][0][count]+=1;bad=[]
        compare(lambda n,v,l=0:bad.append(n) if v>l else None,'reported',altered,clean(independent),1e-12)
        assert bad==[f'reported/{key}/0/{count}']
    # A source formation failure remains in the all-preparation denominator.
    source['formation_opposing'][:,1]=False;failed=observations(cfg,source,collected)
    assert all(r['context_both_source_count']==1 and r['all_preparations']==2 for r in failed['robust_rows'])


def test_a_quiet_graph_change_is_not_an_effective_challenge_and_noneligible_cells_remain_visible():
    from tests.test_endogenous_identity_readouts import config,case
    from benchmarks.stage_response.endogenous_identity_audit import observe_family
    cfg=config();source=np.array([1,1,0,-1]);c=as_collected(case(cfg,'divided'));ud=as_collected(case(cfg,'undivided'))
    quiet=observe_family(cfg,source,c,ud,c)
    assert quiet['return_to_local'][:3].all() and not quiet['effective_context_challenge'].any()
    assert quiet['min_actual_last_window_production_ratio'][0]!=quiet['min_marker_production_ratio'][0]
    assert not quiet['eligible'][3] and quiet['min_marker_production_ratio'][3] is None
    assert sum(quiet['all_cell_band_counts'][-1])==16
    broken=copy.deepcopy(c);broken['windows'][2]['GN'][0]=ud['windows'][2]['GN'][2]
    bad=observe_family(cfg,source,broken,ud,c)
    assert not bad['band_retention'][0] and not bad['inheritance'][0]
    assert bad['inheritance'][1:3].all()


def test_independent_canonical_naive_band_disagreements_are_explicit(tmp_path):
    from tests.test_endogenous_identity_readouts import config,initial,save_cases,case,roots
    from benchmarks.stage_response.endogenous_identity_audit import observations
    cfg=config();source=initial(cfg);save_cases(tmp_path,cfg);collected={}
    for path in (tmp_path/'cases').glob('*.npz'):
        with np.load(path) as z:collected[path.stem]=as_collected(dict(z))
    collected['naive-local-divided-BDF']['windows'][2]['GN'][3]=roots()['G'][:2]
    out=observations(cfg,source,collected)
    assert any(r.get('naive') and r['flag']=='all_cell_bands_2' and r['descendants']==[3] for r in out['solver_mismatches'])


def test_independent_pinned_parent_and_source_only_diagnostics():
    from benchmarks.stage_response.endogenous_identity_audit import provenance
    cfg=fixture()[0];repo=Path(__file__).parents[1]
    with np.load(Path(cfg['source']['root'])/'initial.npz') as z:initial=dict(z)
    precheck=json.loads((repo/'docs/endogenous_identity_precheck.json').read_text());checks=[]
    count=provenance(cfg,initial,precheck,lambda n,v,l=0:checks.append((n,float(v),float(l),bool(np.isfinite(v) and v<=l))))
    assert count==661
    assert all(ok for _,_,_,ok in checks),[q for q in checks if not q[-1]][:10]


def test_full_manufactured_saved_cube_and_countercancellation_defect(tmp_path):
    from tests.test_endogenous_identity_runner import manufactured,source,save_old_common
    from benchmarks.stage_response.endogenous_identity_readouts import naive_initial
    from embryo.endogenous_identity import solve_case
    from benchmarks.stage_response.endogenous_identity_audit import collect
    cfg=manufactured();initial=source(cfg);naive=naive_initial(cfg);parent=tmp_path/'parent';root=tmp_path/'new'
    cfg['source']['root']=str(parent);save_old_common(cfg,initial,naive,parent);(root/'cases').mkdir(parents=True)
    for task in tasks(cfg):
        case,_=solve_case(cfg,naive if task['naive'] else initial,*[task[k] for k in ['source_clock','pi','context','count','solver']])
        np.savez_compressed(root/'cases'/(task['key']+'.npz'),**case)
    def check_all():
        records=[];out,maxima=collect(cfg,initial,root,lambda n,v,l=0:records.append((n,float(v),float(l),bool(np.isfinite(v) and v<=l))))
        return out,maxima,records
    out,maxima,records=check_all()
    assert len(out)==48 and len(records)>21000
    assert all(ok for _,_,_,ok in records),[q for q in records if not q[-1]][:10]
    assert maxima['jacobian']<cfg['limits']['independent_jacobian']
    path=root/'cases/c0-00-local-divided-Radau.npz'
    with np.load(path) as z:case=dict(z)
    n=len(case['phase4_capacities']);case['phase4_state'][-1,15*n]+=.01;case['phase4_state'][-1,15*n+1]-=.01
    np.savez_compressed(path,**case)
    _,maxima,records=check_all()
    assert maxima['ligand_budget']>cfg['limits']['relative_ligand_budget']
    assert maxima['global_ligand']<cfg['limits']['relative_ligand_budget']
    assert maxima['exchange_sum']<cfg['limits']['transport_conservation']
    assert any('/ligand' in name and not ok for name,_,_,ok in records)
