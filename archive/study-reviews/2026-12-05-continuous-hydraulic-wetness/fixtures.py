"""Check passive ports, funded finite filling and old-cutoff continuity."""
from copy import deepcopy
import importlib.util
from pathlib import Path
import pickle
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("wetness_fixture_driver",HERE/"run.py")
run=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=run
spec.loader.exec_module(run)


def ports():
    edge=np.array([[0,1],[1,2]])
    c=np.array([.2,.3])
    volume=np.array([.1,0.,.4])
    v0=np.array([.01,.01,.01])
    k=np.array([.2,.5,.3])*run.wetness(volume,v0)
    pressure=run.head(volume,v0)
    p,B,pairs,g=run.port_network(3,edge,c,k,pressure)
    assert run.head(np.array([0.]),np.array([.01]))[0]==0.
    assert p.min()>=0. and p.max()<=pressure.max()*(1.+1e-12)
    flux=k*(pressure-p)
    power=float(pressure@flux)
    diss=float(np.sum(c*(p[edge[:,0]]-p[edge[:,1]])**2)+np.sum(k*(pressure-p)**2))
    np.testing.assert_allclose(power,diss,rtol=1e-12,atol=1e-10)
    bulk=np.column_stack((volume,2.*volume))
    delta,_,_=run.exchange(pairs,g,pressure,volume,bulk,np.zeros_like(bulk),.025,1e-5)
    np.testing.assert_allclose(delta.sum(axis=0),0.,rtol=0.,atol=1e-12)
    assert float(pressure@delta[:,0])<=0.
    return dict(power=power,dissipation=diss,water_salt_balance=delta.sum(axis=0).tolist(),
                zero_volume_pressure=0.,passive=True)


def fixture(path):
    with path.open("rb") as file: saved=pickle.load(file)
    refs=run.donor.base.load()
    _,local,model,geo,_=refs
    local.screen.params(model,geo,35.,.8)
    m=run.Motion(.5,1.,refs,True)
    original=deepcopy(saved["motion"])
    vars(m).update(original["state"])
    vars(m.record).update(original["record"])
    vars(m.registry).update(original["registry"])
    run.persistent.current=m
    run.persistent.moving_geo=geo
    g=geo.Contacts(**deepcopy(saved["g"]))
    net=m.graph(g,saved["normals"],saved["offsets"])
    vars(m).update(deepcopy(original["state"]))
    for key in ("bank","lift","engaged","blocked","previous","active_edges","suppliers","failures"):
        if key in saved["net"]: setattr(net,key,deepcopy(saved["net"][key]))
    net.refresh_storage()
    m.net=net
    fluid,stress=saved["fluid"].copy(),saved["stress"].copy()
    age,rho,supply,load,seal=[saved[k] for k in ("t","rho","supply","load","seal")]
    base=deepcopy({k:v for k,v in vars(m).items() if k not in run.common.EXCLUDE and k not in
                   {"guard_rates","event_trace","rate_trace","graph_keys","align_zero_rows","align_brackets"}})
    dynamic=deepcopy({k:v for k,v in vars(net).items() if k in saved["net"]})
    def restore():
        vars(m).update(deepcopy(base)); vars(net).update(deepcopy(dynamic))
        m.guard_rates=[]
    i=saved["guard"][1]
    original_free=net.recover(fluid[:,0],age)[0]
    probes=[]
    from unittest.mock import patch
    with patch.object(run.persistent.moving.solver.base.EdgeNetwork,"solve_group",run.persistent.moving.volume_constraint):
        for epsilon in (1e-7,1e-8,1e-9):
            for side in (-1,1):
                restore()
                value=fluid.copy()
                difference=.001+side*epsilon-original_free[i]
                concentration=value[i,1]/value[i,0]
                value[i]+=(difference,difference*concentration)
                rec=net.recover(value[:,0],age)
                p=m.trial.radius_for_driver(model,g,value[:,0],rec[0],rho)
                port_head=net.state(rec[0],rec[2])[2]
                np.testing.assert_allclose(p*run.physical.PRESSURE_UNIT,port_head,rtol=1e-14,atol=1e-12)
                h=1e-9
                delta,bath,_,_=m.rates(model,g,value,rec[0],p,rec[5],rec[2],dict(supply=supply,load=load),stress,seal,h)
                end=net.recover((value+delta)[:,0],age+h)
                error=float(abs(delta.sum(axis=0)-bath).max(initial=0.))
                assert error<1e-12
                probes.append(dict(epsilon=epsilon,side=side,free_rate=float((end[0][i]-rec[0][i])/h),
                                   source_rate=float(m.pending_feed[i,0]/h),balance=error))
        jumps=[abs(probes[j+1]["free_rate"]-probes[j]["free_rate"]) for j in (0,2,4)]
        assert jumps[2]<.1*jumps[0]+1e-5 and jumps[2]<.01,jumps
        restore()
        net.bank[:]=0.
        net.refresh_storage()
        before=net.bank.copy()
        delta=np.zeros_like(fluid)
        p=np.full(len(fluid),2.*net.load.max()+1.)
        net.change(np.zeros(len(net.active_edges)),p,np.eye(len(fluid)),original_free,fluid,delta,.025,0.)
        np.testing.assert_array_equal(net.bank,before)
        np.testing.assert_array_equal(delta,0.)
        charges=[]
        for h in (1e-6,5e-7):
            restore()
            net.bank[:]=0.;net.refresh_storage()
            delta=np.zeros_like(fluid)
            net.change(np.zeros(len(net.active_edges)),p,np.eye(len(fluid)),original_free,fluid,delta,.025,h)
            assert net.inventory>0.
            np.testing.assert_allclose(delta.sum(axis=0),0.,rtol=0.,atol=1e-12)
            assert (fluid+delta-net.held)[:,0].min()>-1e-12
            charges.append(net.inventory)
        assert .49<charges[1]/charges[0]<.51,charges
    return dict(file=path.name,contact=saved["name"],probes=probes,jumps=jumps,
                zero_time_charge=0.,finite_time_charges=charges,
                geometric_wetting_volume_quantiles=np.quantile(net.v0,[0.,.25,.5,.75,1.]).tolist(),
                common_pressure_units_checked=True)


def main():
    reports=[fixture(p) for p in sorted((HERE.parent/"2026-12-05-event-aligned-hydraulics/failure-checkpoints").glob("*.pkl"))]
    assert len(reports)==4
    run.common.write(HERE/"fixtures.json",dict(ports=ports(),states=reports))
    for row in reports: print(row["file"],row["jumps"],row["finite_time_charges"])
    print("Passive conservative ports and four continuous saved-state fixtures passed")


if __name__=="__main__": main()
