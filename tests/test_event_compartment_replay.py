import copy
import numpy as np
import pytest
from embryo.event_compartment_replay import EventCompartmentReplay
from test_compartment_replay import fixture


def setup():
    rows,events=fixture();sides=[]
    for event in events:
        record=dict(parent=event['parent'],time=event['time'])
        for name,scale in [('before',1.),('after',2.)]:
            v=np.array(event['volumes_'+name]);n=len(v)
            g=scale*(np.ones((n,n))-np.eye(n))
            record[name]=dict(time=event['time'],ids=event['ids_'+name],volumes=v.tolist(),
                              delta=((g-np.diag(g.sum(1)))/v[:,None]).tolist())
        sides.append(record)
    return rows,events,sides


def test_distinct_event_graph_limits_are_not_smoothed_together():
    rows,events,sides=setup();r=EventCompartmentReplay(rows,events,sides,1)
    for event in events:
        for name,scale in [('before',1.),('after',2.)]:
            ids=event['ids_'+name];n=len(ids)
            g=r.geometry(event['time'],ids)[1]
            np.testing.assert_allclose(g,scale*(np.ones((n,n))-np.eye(n)),atol=1e-14)
        # Geometric volume and molecule accounting remain conservative at the jump.
        before=r.geometry(event['time'],event['ids_before'])[0]
        after=r.geometry(event['time'],event['ids_after'])[0]
        np.testing.assert_allclose(r.event_transfer(event)@before,after,atol=1e-14)


def test_downsampling_preserves_measured_event_graphs_and_constant_control():
    rows,events,sides=setup()
    dense=EventCompartmentReplay(rows,events,sides,1)
    sparse=EventCompartmentReplay(rows,events,sides,1,stride=2)
    frozen=EventCompartmentReplay(rows,events,sides,1,frozen=True)
    for event in events:
        for name in ('before','after'):
            ids=event['ids_'+name]
            np.testing.assert_allclose(dense.geometry(event['time'],ids)[1],sparse.geometry(event['time'],ids)[1])
    np.testing.assert_allclose(frozen.geometry(.1,rows[0]['ids'])[1],frozen.geometry(.25,rows[0]['ids'])[1])
    with pytest.raises(ValueError):dense.geometry(.9,rows[0]['ids'])


def test_missing_or_mismatched_event_side_is_rejected():
    rows,events,sides=setup()
    with pytest.raises(ValueError):EventCompartmentReplay(rows,events,sides[:-1],1)
    bad=copy.deepcopy(sides);bad[0]['after']['time']+=.01
    with pytest.raises(ValueError):EventCompartmentReplay(rows,events,bad,1)


def test_observer_only_wraps_completion_and_preserves_daughter_schedule(monkeypatch):
    import embryo.geometry_recording as recorder
    from types import SimpleNamespace
    calls=[]
    sim=SimpleNamespace(time=1.,event_audits=[],recorded_divisions=[],value=0)
    def complete(self,*args,**kwargs):
        calls.append((args,kwargs));self.value=1;self.event_audits.append({'parent':10})
    monkeypatch.setattr(recorder.InheritanceGpu,'_complete_division',complete)
    monkeypatch.setattr(recorder,'compact_geometry',lambda s:{'value':s.value})
    # A real subclass instance is needed for super(); bypass allocation in this unit test.
    instance=object.__new__(recorder.RecordedInheritanceGpu);instance.__dict__.update(sim.__dict__)
    instance._complete_division(3,token='unchanged')
    assert calls==[((3,),{'token':'unchanged'})]
    assert instance.recorded_divisions==[dict(parent=10,time=1.,before={'value':0},after={'value':1})]
