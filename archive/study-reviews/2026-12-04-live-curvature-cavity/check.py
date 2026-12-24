"""Verify activation timing and the readout of real paths through small lobes."""
import json
from types import SimpleNamespace

import numpy as np

from run import HERE, Motion, PhysicalRecorder, base, pressure


def switch_check():
    refs=base.load()
    trial,local,model,geo,_=refs
    motion=Motion(.5,refs)
    t=18.
    row=next(r for r in local.screen.snapshots(geo,1314) if r["t"]==t)
    g=row["g"]
    with np.load(local.SCREEN/"checkpoint_1314.npz") as source:
        k=int(np.flatnonzero(source["epochs"][:,0]==t)[0])
        normals=source[f"{k:03d}:outer_normals"]
    v=row["fluid"][:,0]
    rho=row["rho"]
    motion.net=SimpleNamespace(age=t)
    native=motion.nominal(model,g,v,v,rho)
    # A mechanics call at the end of the preceding interval must not anchor.
    np.testing.assert_array_equal(motion.pressure_driver(model,g,v,v,rho),native)
    assert motion.switch_anchors is None
    motion.activate(g,normals)
    motion.angle_switched=True
    a=motion.pressure_driver(model,g,v,v,rho)
    np.testing.assert_array_equal(a,native)
    assert motion.switch_anchors is not None
    shift=motion.pressure_driver(model,g,v,v+1e-4,rho)-motion.nominal(model,g,v,v+1e-4,rho)
    assert float(shift.min())<0.
    return dict(switch_error=float(abs(a-native).max()),max_perturbed_change=float(abs(shift).max()))


def chain_check():
    edges=np.column_stack((np.arange(4),np.arange(1,5)))
    pairs=[(str(i),str(i+1)) for i in range(5)]
    graph=SimpleNamespace(edge=edges,pairs=pairs)
    net=SimpleNamespace(g=graph,geo=SimpleNamespace(WET=.001),neck=SimpleNamespace(LENGTH=.02),
                        keys=[tuple(sorted((pairs[a],pairs[b]))) for a,b in edges],engaged=np.ones(4,dtype=bool),
                        width=np.full(4,.004),area=np.full(4,1e-4))
    free=np.array([.01,.0005,.0005,.0005,.01])
    store=np.full(4,1e-5)
    owned=free+.5*np.bincount(edges.ravel(),np.repeat(store,2),minlength=5)
    q=np.full(4,.01)
    rec=PhysicalRecorder()
    rec.record(18.,.005,net,owned,free,store,np.zeros(4),np.zeros(4,dtype=bool),q,np.full(4,.1),np.full(5,.1))
    assert rec.expanded_peak_sites==5 and rec.expanded_peak_wet==2
    assert rec.max_hops==4 and rec.four_hop_time==.005
    np.testing.assert_allclose(rec.relay_water,3*.01*.005,rtol=0.,atol=1e-16)
    blocked=PhysicalRecorder()
    blocked.record(18.,.005,net,owned,free,store,np.zeros(4),np.zeros(4,dtype=bool),q,
                   np.array([.1,.1,.0,.1]),np.full(5,.1))
    assert blocked.four_hop_time==0.
    return dict(physical_hops=rec.max_hops,relay_water=rec.relay_water,blocked_hop_time=blocked.four_hop_time)


def main():
    out=dict(switch=switch_check(),chain=chain_check())
    (HERE/"preflight.json").write_text(json.dumps(out,indent=2)+"\n")
    print("Switch and physical chain checks passed")


if __name__=="__main__":
    main()
