"""Replay a failed event state and probe the two sides of its wet threshold."""
from copy import deepcopy
import importlib.util
from pathlib import Path
import pickle
import sys
from unittest.mock import patch

import numpy as np

HERE=Path(__file__).resolve().parent


def load_module(name,filename):
    spec=importlib.util.spec_from_file_location(name,HERE/filename)
    module=importlib.util.module_from_spec(spec)
    sys.modules[name]=module
    spec.loader.exec_module(module)
    return module


def equal(a,b):
    if isinstance(a,np.ndarray): np.testing.assert_array_equal(a,b)
    elif isinstance(a,dict):
        assert set(a)==set(b)
        for k in a: equal(a[k],b[k])
    elif isinstance(a,(list,tuple)):
        assert len(a)==len(b)
        for x,y in zip(a,b): equal(x,y)
    else: assert a==b,(a,b)


def main():
    run=load_module("event_probe_driver","run.py")
    aligned=load_module("event_probe_alignment","aligned.py")
    aligned.D=run
    reports=[]
    for path in sorted((HERE/"failure-checkpoints").glob("*.pkl")):
        with path.open("rb") as file: checkpoint=pickle.load(file)
        refs=run.donor.base.load()
        _,local,model,geo,_=refs
        local.screen.params(model,geo,35.,.8)
        m=aligned.make_motion()(.5,1.,refs,True)
        original=deepcopy(checkpoint["motion"])
        vars(m).update(original["state"])
        vars(m.record).update(original["record"])
        vars(m.registry).update(original["registry"])
        run.persistent.current=m
        run.persistent.moving_geo=geo
        g=geo.Contacts(**deepcopy(checkpoint["g"]))
        net=m.graph(g,checkpoint["normals"],checkpoint["offsets"])
        vars(m).update(deepcopy(original["state"]))
        vars(net).update(deepcopy(checkpoint["net"]))
        m.net=net
        m.is_trial=True
        fluid,stress=checkpoint["fluid"].copy(),checkpoint["stress"].copy()
        age,rho,supply,load,seal=[checkpoint[k] for k in ("t","rho","supply","load","seal")]
        with patch.object(run.donor.base,"rates",m.rates), \
             patch.object(run.donor.prior,"physical_exchange",m.audited_exchange), \
             patch.object(run.donor.engine.Network,"recover",run.recover_trace), \
             patch.object(run.persistent.moving.solver.base.EdgeNetwork,"solve_group",run.persistent.moving.volume_constraint):
            rec,p=aligned.data(m,net,fluid,age,rho)
            snapshot=aligned.save(m,net)
            observations=[]
            trial_outcomes=[]
            for _ in range(2):
                trial_outcomes.append(aligned.trial(m,net,fluid,stress,rec,p,age,rho,supply,load,seal,1e-6))
                changed_input=float(m.injected[0]-snapshot[0]["injected"][0])
                aligned.restore(m,net,snapshot)
                equal(aligned.save(m,net),snapshot)
            assert trial_outcomes[0]==trial_outcomes[1]
            assert changed_input>0.,"Rollback fixture must exercise real external input"
            i=checkpoint["guard"][1]
            for epsilon in (1e-7,1e-8,1e-9):
                for side in (-1,1):
                    for h in (1e-9,5e-10):
                        aligned.restore(m,net,snapshot)
                        changed=fluid.copy()
                        delta=geo.WET+side*epsilon-rec[0][i]
                        concentration=changed[i,1]/changed[i,0]
                        changed[i,0]+=delta
                        changed[i,1]+=delta*concentration
                        start,pressure=aligned.data(m,net,changed,age,rho)
                        update,bath,_,_=m.rates(*aligned.arguments(m,net,changed,stress,start,pressure,supply,load,seal,h))
                        info=m.trace_exchange
                        donor=i in np.flatnonzero(m.pending_feed[:,0]>0.)
                        end=net.recover((changed+update)[:,0],age+h)
                        # Local counterfactual only: withhold the computed source
                        # while retaining this identical pressure/film step.
                        source=m.pending_feed.copy()
                        without_source=net.recover((changed+update-source)[:,0],age+h)
                        observations.append(dict(epsilon=epsilon,side=side,probe_step=h,start_free=float(start[0][i]),
                            donor=bool(donor),native_rate=float(info["native"][i,0]/h),
                            film_exchange_rate=float(info["delta"][i,0]/h),
                            donor_source_rate=float(m.pending_feed[i,0]/h),
                            free_rate=float((end[0][i]-start[0][i])/h),
                            without_source_free_rate=float((without_source[0][i]-start[0][i])/h),
                            inventory_balance=float(abs(update.sum(axis=0)-bath).max(initial=0.))))
                        assert observations[-1]["inventory_balance"]<1e-12
            reports.append(dict(file=path.name,t=age,name=checkpoint["name"],free=checkpoint["free"],
                rollback_exact=True,trial_repeated=True,trial_external_water=changed_input,probes=observations))
    assert len(reports)==4
    run.common.write(HERE/"probe-summary.json",reports)
    for x in reports:
        print(x["file"],x["t"],x["name"],x["free"],x["rollback_exact"])
        for r in x["probes"]: print(r)


if __name__=="__main__": main()
