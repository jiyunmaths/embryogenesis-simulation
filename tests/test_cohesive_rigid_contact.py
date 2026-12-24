import numpy as np
from embryo.cohesive_rigid_contact import simulate, force, incidence

def test_force_driven_and_fixed_controls():
    volumes=np.array([1.,1.,4.])
    for branch in ('event','impermeable','uniform','fixed','subthreshold'):
        t,y,phase,events=simulate(1.,volumes,branch,80)
        assert t[-1]==4
        assert np.min(y[:,0])>=0
        assert [e[0] for e in events]==(['open','close'] if branch in ('event','impermeable','uniform') else [])
        assert np.max(np.abs(y[:,3:6]-y[0,3:6]-y[:,6:9]@incidence().T))<1e-11
        assert abs(force(.5)-1)<1e-14
        if branch=='uniform': assert np.max(abs(y[:,3:6]/volumes-.4))<1e-12
        if branch=='impermeable': assert np.max(abs(y[:,7:9]))==0


def test_numpy_scalars_are_json_serializable():
    import json
    from benchmarks.cohesive_rigid_contact import json_scalar
    encoded=json.dumps({"pass":np.bool_(True),"value":np.float64(1.25)},default=json_scalar)
    assert json.loads(encoded)=={"pass":True,"value":1.25}
