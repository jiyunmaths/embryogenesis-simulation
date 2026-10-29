import importlib.util
import json
from pathlib import Path
import numpy as np

from embryo.event_compartment_replay import EventCompartmentReplay
from test_event_compartment_replay import setup


def load(name,file):
    spec=importlib.util.spec_from_file_location(name,Path(__file__).resolve().parents[1]/file)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module


def test_independent_event_reconstruction_matches_both_limits_and_interiors(tmp_path):
    module=load('event_audit_test','archive/study-reviews/2026-10-28-extracellular-geometry-refinement/review.py')
    rows,events,sides=setup()
    for name,obj in [('rows',rows),('events',events),('sides',sides)]:
        (tmp_path/(name+'.json')).write_text(json.dumps(obj))
    config=dict(duration=1.,eta=.1)
    protocol=dict(config=config,sources={'fine':{key:str(tmp_path/(key+'.json')) for key in ('rows','events','sides')}})
    for stride in (1,2,4):
        for frozen in (False,True):
            independent=module.IndependentEventGeometry(protocol,dict(clock='fine',stride=stride,arm='division_only' if frozen else 'moving'))
            production=EventCompartmentReplay(rows,events,sides,1,stride=stride,frozen=frozen)
            for ids,(times,graphs) in production.epochs.items():
                for t in [times[0],times[-1],(times[0]+times[-1])/2]:
                    v,g,_=production.geometry(t,list(ids));w,h,_,_=independent.sample(t,list(ids))
                    np.testing.assert_allclose(v,w,atol=1e-14)
                    np.testing.assert_allclose(g,h,atol=1e-14)


def test_registered_integrator_handles_measured_graph_jumps_and_conservative_birth():
    module=load('event_runner_test','archive/study-reviews/2026-10-28-extracellular-geometry-refinement/replay.py')
    rows,events,sides=setup();replay=EventCompartmentReplay(rows,events,sides,1)
    config=dict(duration=1.,interval=.1,eta=.1,theta=.5,alpha=10.,K=.9,tau_g=.1,tau_f=.1,
                length_squared=.03,rtol=1e-10,atol=1e-12)
    y=np.array([2.,5.,.7,.2,3.,4.])
    a=module.engine.solve(replay,y,config,'Radau');b=module.engine.solve(replay,y,config,'BDF')
    assert module.logerr(a['leaf'],b['leaf'])<1e-5
    assert float(a['event_budget'])<1e-12
    for j in range(2):
        before=a[f'event_before_{j}'];after=a[f'event_after_{j}'];T=a[f'event_map_{j}']
        np.testing.assert_allclose(after.reshape(3,-1),before.reshape(3,-1)@T.T,atol=1e-14)
