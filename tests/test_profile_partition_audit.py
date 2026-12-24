"""Independent amount, signal and response-reader preflight checks."""
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.profile_partition_audit import (
    augmented_rates,band_codes,bounds,case_outcomes,cell_drift,complex_jacobian,fork,
)
from embryo.tristable import TristableCircuit
from embryo.profile_partition import Equations
from benchmarks.stage_response.profile_partition import outcome as producer_outcome


def configuration():
    return json.loads((Path(__file__).resolve().parents[1]/'docs/progenitor_formation_protocol.json').read_text())


def source_initial():
    return dict(x=np.array([[[.5,1.2,2.,.3],[1.5,.1,4.,.4]]]),
        F=np.full((1,2),.06),Q=np.array([.12]),production=np.array([.4]),
        degradation=np.array([.3]),initial_total=np.array([.02]))


def test_independent_published_cell_rates():
    cfg=configuration();p=cfg['parameters'];rng=np.random.default_rng(281)
    x=rng.uniform(.02,.95,(21,4))*bounds(p);F=rng.uniform(.005,.15,21)
    expected=np.array([TristableCircuit(p,float(f)).rhs(v) for v,f in zip(x,F)])
    np.testing.assert_allclose(cell_drift(p,x,F),expected,atol=4e-15,rtol=4e-15)


def test_all_forks_preserve_amounts_capacity_ligand_and_historical_budget():
    source=source_initial()
    for arm in ['undivided','copied','partitioned']:
        d=fork(source,0,arm);x=d['x'];v=d['capacities'];n=len(x)
        assert v.sum()==2.
        for family in range(2):
            selected=d['family']==family
            np.testing.assert_allclose((v[selected,None]*x[selected,:3]).sum(0),source['x'][0,family,:3],atol=1e-15)
            np.testing.assert_array_equal(x[selected,3],np.full(selected.sum(),source['x'][0,family,3]))
        assert d['y'][4*n]==source['Q'][0]
        np.testing.assert_array_equal(d['y'][-2:],[.4,.3])
        np.testing.assert_array_equal(d['y'][4*n+1:-2],0.)


def test_unequal_capacity_raises_concentration_without_illegal_upper_clipping():
    source=source_initial();source['x'][0,:,1]=bounds(configuration()['parameters'])[1]
    d=fork(source,0,'partitioned');B=bounds(configuration()['parameters'])
    assert (d['x'][::2,1]>B[1]).all()
    np.testing.assert_allclose(d['x'][::2,:3],source['x'][0,:,:3]*(.5/.45))
    np.testing.assert_allclose(d['x'][1::2,:3],source['x'][0,:,:3]*(.5/.55))


def test_copied_daughters_reproduce_parent_full_drift_and_total_source():
    cfg=configuration();source=source_initial()
    mother=fork(source,0,'undivided');daughter=fork(source,0,'copied')
    a=augmented_rates(cfg,mother['y'],mother['capacities'])
    b=augmented_rates(cfg,daughter['y'],daughter['capacities'])
    np.testing.assert_allclose(b[:16].reshape(4,4),np.repeat(a[:8].reshape(2,4),2,axis=0),atol=1e-15)
    np.testing.assert_allclose(b[16],a[8],atol=1e-15)
    np.testing.assert_allclose(b[-2:],a[-2:],atol=1e-15)


def test_complex_jacobian_has_capacity_weighted_source_and_amount_signal():
    cfg=configuration();d=fork(source_initial(),0,'partitioned');y=d['y'];v=d['capacities'];n=len(v)
    J=complex_jacobian(cfg,y,v);l=cfg['ligand_parameters'];p=cfg['parameters'];F=y[4*n]/v.sum()
    for i in range(n):
        G,N,R,E=d['x'][i]
        dq=l['vsf']*l['z']*l['Kaf']**l['z']*N**(l['z']-1)/(l['Kaf']**l['z']+N**l['z'])**2
        np.testing.assert_allclose(J[4*n,4*i+1],v[i]*dq,rtol=2e-15)
        de=p['va']*R*p['Kd']/(F+p['Kd'])**2*(1-E)/(p['Ka']+1-E)/v.sum()
        np.testing.assert_allclose(J[4*i+3,4*n],de,rtol=2e-15)
    np.testing.assert_allclose(J[4*n],J[-2]-J[-1],atol=1e-15)


def test_producer_augmented_rhs_and_jacobian_match_independent_rational_rates():
    cfg=configuration();d=fork(source_initial(),0,'partitioned')
    expected=augmented_rates(cfg,d['y'],d['capacities'])
    f,J=Equations(cfg,d['capacities']).evaluate(d['y'])
    np.testing.assert_allclose(f,expected,atol=4e-15,rtol=4e-15)
    np.testing.assert_allclose(J,complex_jacobian(cfg,d['y'],d['capacities']),atol=2e-14,rtol=2e-14)


def test_other_and_coactive_stay_visible_in_source_tags():
    B=np.array([2.,4.,1.,1.])
    np.testing.assert_array_equal(band_codes(np.array([[.1,3.6],[1.8,.2],[1.2,2.4],[1.59,.44]]),B),[0,1,2,3])


def test_family_outcomes_use_actual_size_and_do_not_inflate_opposing_counts():
    cfg=configuration();cfg.update(cells=4,sample_interval=1.,readout_times=[50.,100.],limits={'profile_GN_distance':.05})
    B=bounds(cfg['parameters']);GN=np.array([[.05,.9],[.05,.9],[.9,.05],[.9,.05]])*B[:2]
    initial={'donor_GN':GN[None],'ids':np.array([0]),'x':np.zeros((1,4,4))};initial['x'][0,:,:2]=GN;cache={}
    for arm in ['undivided','copied','partitioned']:
        family=np.arange(4) if arm=='undivided' else np.repeat(np.arange(4),2)
        v=np.ones(4) if arm=='undivided' else np.tile([.45,.55],4)
        n=len(family);windows=np.tile(GN[family],(2,1,1));state=np.zeros((101,6*n+3))
        for t in [50,100]:state[t,:4*n].reshape(n,4)[:,:2]=GN[family]
        initial_y=np.zeros(6*n+3);initial_y[:4*n].reshape(n,4)[:,:2]=GN[family]
        cache[0,arm,'BDF']={'family':family,'capacities':v,'window_GN':windows,'state':state,'initial_y':initial_y}
    mother=case_outcomes(cfg,initial,cache,0,'undivided','BDF')
    np.testing.assert_array_equal(mother['family_retained_counts'],1)
    assert mother['family_retained'].all() and mother['retained_opposing']
    copied=case_outcomes(cfg,initial,cache,0,'copied','BDF')
    np.testing.assert_array_equal(copied['family_retained_counts'],2)
    assert copied['retained_opposing']
    # One G-family daughter changes band; three G daughters still exist, but
    # there is only one all-G family, so opposing pattern criterion must fail.
    cache[0,'partitioned','BDF']['window_GN'][:,4]=np.array([.4,.6])*B[:2]
    # Another daughter remains strict G but changes enough to fail coordinate
    # retention. Band-only and complete-profile criteria must stay distinct.
    cache[0,'partitioned','BDF']['window_GN'][:,6]=np.array([.81,.05])*B[:2]
    partitioned=case_outcomes(cfg,initial,cache,0,'partitioned','BDF')
    assert not partitioned['opposing'].any()
    assert partitioned['family_retained_counts'][2]==1
    assert partitioned['family_band_counts'][3]==2
    assert partitioned['family_retained_counts'][3]==1
    np.testing.assert_allclose(partitioned['weighted_family_GN'][:,2],np.tile([.675,.2975],(2,1)))
    produced=producer_outcome(cfg,initial,0,'partitioned','BDF',cache[0,'partitioned','BDF'],cache[0,'undivided','BDF'])
    assert set(produced)==set(partitioned)
    for key,value in partitioned.items():
        if isinstance(value,str):assert produced[key]==value
        else:np.testing.assert_allclose(produced[key],value,atol=1e-14)
