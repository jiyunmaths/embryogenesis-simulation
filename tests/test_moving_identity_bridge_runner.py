import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import moving_identity_bridge as study


def cfg():return json.loads(Path('docs/moving_identity_bridge_protocol.json').read_text())


def test_prospective_scope_has32_unique_paths_and_one_engineered_preparation():
    c=cfg();rows=study.tasks(c)
    assert len(rows)==len({r['key'] for r in rows})==32
    assert c['source_clocks']==[0,1] and c['preparations']==[0]
    assert c['new_histories']==c['new_formation']==0
    assert c['levels']==[dict(cap=.0015625,energy_fraction=.005),dict(cap=.00078125,energy_fraction=.0025)]
    assert c['workers']==8 and c['maximum_case_seconds']==7200


def test_source_resize_is_explicit_and_medium_is_declared_not_fitted():
    c=cfg()
    for clock in c['source_clocks']:
        physical,budgets,meta,pins=study.prepare_source(c,clock)
        assert physical.shape==(21,) and budgets.shape==(34,) and len(pins)==2
        np.testing.assert_array_equal(meta['source_codes'],[1,0,1,0])
        np.testing.assert_allclose(physical[20]/meta['capacities'][4],np.mean(physical[16:20]/meta['capacities'][:4]),rtol=0,atol=1e-16)
        np.testing.assert_allclose(meta['capacity_rescaling'],meta['capacities'][:4]/meta['source_old_capacities'],rtol=0,atol=0)
        np.testing.assert_allclose(meta['initial_gene_amounts'],meta['capacities'][:4,None]*physical[:16].reshape(4,4)[:,:3],rtol=0,atol=0)
        assert np.all(budgets[:26]>=0) and np.array_equal(budgets[26:],np.zeros(8))


def test_constructed_source_has_zero_incremental_gene_budget():
    c=cfg();coupler,state,meta,pins=study.make_coupler(c,0,'full',1,'Radau')
    assert coupler.tracking_residual(state.chemicals,state.budgets)==0
    assert coupler.observe(state)['budget_residual']==0
    assert len(state.budgets)==34


def test_manufactured_window_and_regeneration_readout_subtracts_history():
    c=cfg();V=np.ones(5);x=np.array([[2.,.05,4.,.4],[.02,1.7,1.,.1],[2.,.05,4.,.4],[.02,1.7,1.,.1]])
    history=np.r_[200.,180.,np.ones(24)*500.,np.zeros(8)]
    z=np.tile(np.r_[x.ravel(),np.ones(5)*.06,history],(401,1));t=np.arange(401)*.25
    z[:,23:35]+=t[:,None]*x[:,:3].ravel()
    z[:,47:55]=t[:,None]*x[:,:2].ravel()
    data=dict(sample_times=t,sample_states=z,capacities=V,initial_budgets=history,
        initial_gene_amounts=x[:,:3],source_codes=np.array([1,0,1,0]))
    out=study.observations(c,data)
    assert out['all_four_retained_regenerated']
    np.testing.assert_allclose(out['production_ratios'],[[90]*4,[100]*4],atol=1e-12)
    z[360,23:35]=history[2:14];assert not study.observations(c,data)['all_four_retained_regenerated']


def test_structural_worker_failure_cancels_queue_before_stopping_owned_children():
    calls=[]
    class Future:
        def cancel(self):calls.append('cancel')
    class Process:
        def is_alive(self):return True
        def terminate(self):calls.append('terminate')
    class Pool:
        _processes={1:Process(),2:Process()}
        def shutdown(self,wait,cancel_futures):
            assert wait and cancel_futures
            calls.append('shutdown')
    study.stop_failed_pool(Pool(),[Future(),Future()])
    assert calls==['cancel','cancel','terminate','terminate','shutdown']
