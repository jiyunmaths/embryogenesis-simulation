"""Check shared volume constraints and a frozen pre-motion epoch."""
import json
from types import SimpleNamespace

import numpy as np

from run import HERE, Motion, load
from neck_network import EdgeNetwork


def shared_storage():
    net = EdgeNetwork.__new__(EdgeNetwork)
    net.g = SimpleNamespace(edge=np.array([[0,1],[1,2]]))
    free = np.array([.013,.018,.020])
    net.cavity_volume = lambda edge,v: (.20+.1*edge)*v.sum()
    stored = np.array([net.cavity_volume(k,free[p]) for k,p in enumerate(net.g.edge)])
    owned = free+.5*np.bincount(net.g.edge.ravel(),np.repeat(stored,2),minlength=3)
    out,failure = net.solve_group(owned,owned,np.array([0,1]))
    assert failure is None
    np.testing.assert_allclose(out["free"][1],free,atol=1e-12)
    np.testing.assert_allclose(out["store"],stored,atol=1e-12)
    net.cavity_volume = lambda edge,v:.008 if edge==1 else .001
    impossible = np.array([.025,.003,.03])
    out,failed = net.solve_group(impossible,impossible,np.array([0,1]))
    assert out is None and failed==1
    return dict(owned=owned.tolist(),free=free.tolist(),neck_water=stored.tolist(),
                overdrawn_edge=failed)


def snapshot(seed,geo,pressure,angle):
    model = pressure.screen.load()[0]
    pressure.screen.params(model,geo,angle,.8)
    row = next(x for x in pressure.screen.snapshots(geo,seed) if x["t"]==18.)
    g = row["g"]
    with np.load(pressure.SCREEN/f"checkpoint_{seed}.npz") as data:
        k = int(np.flatnonzero(data["epochs"][:,0]==18.)[0])
        normals = data[f"{k:03d}:outer_normals"]
    offsets = (g.outer_base[0]+g.xyz[0]@normals.T)*geo.R0
    return row,g,normals,offsets


def single_neck():
    trial,pressure,model,geo,neck = load()
    row,g,normals,offsets = snapshot(1314,geo,pressure,35)
    names = trial.REG[1314]
    key = tuple(sorted(names))
    net = EdgeNetwork(g,geo,neck,normals,offsets,256,{key:.007},set())
    e = net.keys.index(key)
    idx = g.edge[e]
    owned = row["fluid"][:,0]
    free,store,*_ = net.recover(owned,18.)
    x,s = net.model(e).reconstruct(owned[idx],.007,net.storage)
    assert s>0.
    np.testing.assert_allclose(free[idx],x,atol=1e-12)
    np.testing.assert_allclose(store[e],s,atol=1e-12)
    return dict(checkpoint=1314,stored=s,independent_debits=x.tolist())


def first_epoch(seed):
    trial,pressure,model,geo,neck = load()
    row,g,normals,offsets = snapshot(seed,geo,pressure,45)
    t = row["t"]
    runner = Motion(seed,.5,trial,pressure,model,geo,neck)
    out,_,b,_,_ = runner.hydraulics(g,row["fluid"].copy(),row["stress"].copy(),row["supply"],
                                    row["load"],row["rho"],row["seal"],.5,.025,model.ARMS["full"])
    np.testing.assert_allclose(out.sum(axis=0)-row["fluid"].sum(axis=0),b,atol=1e-10,rtol=0.)
    return dict(seed=seed,activated=len(runner.record.used),peak_open=runner.record.peak_open,
                transfer=runner.record.gross,failed=len(runner.record.failures),
                storage_error=runner.record.balance)


def main():
    report = dict(manufactured=shared_storage(),legacy_single=single_neck(),frozen_epoch=[first_epoch(h) for h in (1314,1315)])
    (HERE/"numerical_checks.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(report,flush=True)


if __name__=="__main__":
    main()
