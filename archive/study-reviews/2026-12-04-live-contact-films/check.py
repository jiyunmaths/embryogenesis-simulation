"""Audit film filling, inventory limits, geometry and dry-junction conductivity."""
import json
from types import SimpleNamespace

import numpy as np

from run import GAPS, HERE, Network, Recorder, base, film_growth, geometry, ownership


def check_filling(gap):
    capacity=np.array([.001,.001])
    length=np.array([.1,.1])
    pressure=np.array([.3,0.,0.])
    source=np.array([0,0])
    start=np.zeros(2)
    free=np.array([.07,0.,0.])
    full,_,_=film_growth(start,capacity,length,source,pressure,free,gap,.01)
    first,_,_=film_growth(start,capacity,length,source,pressure,free,gap,.005)
    second,_,_=film_growth(first,capacity,length,source,pressure,free,gap,.005)
    np.testing.assert_allclose(full,second,rtol=1e-15,atol=1e-15)
    dry,_,_=film_growth(start,capacity,length,np.array([-1,-1]),pressure,free,gap,.01)
    np.testing.assert_array_equal(dry,start)
    limited=np.array([1e-5,0.,0.])
    small,donor,take=film_growth(start,capacity,length,source,pressure,limited,gap,.01)
    np.testing.assert_allclose(small.sum(),limited.sum(),rtol=0.,atol=1e-16)
    np.testing.assert_allclose(take.sum(),limited.sum(),rtol=0.,atol=1e-16)
    edges=np.array([[0,1],[1,2]])
    net=ownership(edges,take,3)-np.bincount(donor,take,minlength=3)
    np.testing.assert_allclose(net.sum(),0.,rtol=0.,atol=1e-16)
    np.testing.assert_allclose(limited+net,ownership(edges,small,3),rtol=0.,atol=1e-16)
    unsupplied,_,_=film_growth(full,capacity,length,np.array([-1,-1]),pressure,free,gap,.01)
    assert np.all(unsupplied<full)
    return dict(gap=gap,subcycling_error=float(abs(full-second).max()),limited_water=float(take.sum()))


def check_network():
    g=SimpleNamespace(edge=np.array([[0,1],[1,2]]))
    net=SimpleNamespace(g=g,keys=(1,2),length=np.array([.1,.1]),film=np.array([.001,.001]),
                     capacity=np.array([.001,.001]),conductance=np.array([.08,.08]),signature=None,
                     geo=SimpleNamespace(WET=.001))
    free=np.array([.01,0.,.01])
    clear=np.full(3,.1)
    Network.network(net,free,clear)
    np.testing.assert_array_equal(net.ends,[[0,2]])
    np.testing.assert_allclose(net.coeff,[.04],rtol=0.,atol=1e-15)
    np.testing.assert_array_equal(net.dry_fraction,[1.])
    np.testing.assert_array_equal(net.hops,[2])
    assert np.all(net.supply>=0)
    net.film[1]*=.99
    Network.network(net,free,clear)
    assert not len(net.ends) and net.supply[1]>=0
    return dict(series_conductance=.04,shortest_film_path=2,unfilled_path_conductance=0.)


def check_geometry():
    _,local,_,geo,_=base.load()
    capacity=[]
    summary=None
    saved=local.screen.snapshots(geo,1314)
    with np.load(local.SCREEN/"checkpoint_1314.npz") as source:
        for t in (18.,24.):
            row=next(r for r in saved if r["t"]==t)
            g=row["g"]
            k=int(np.flatnonzero(source["epochs"][:,0]==t)[0])
            normals=source[f"{k:03d}:outer_normals"]
            offsets=g.outer_base[0]+g.xyz[0]@normals.T
            owned=row["fluid"][:,0]
            wet=owned>=geo.WET
            for gap in GAPS:
                length,breadth,margin=geometry(g,normals,offsets,gap)
                assert np.all(length>=np.linalg.norm(g.xyz[g.edge[:,0]]-g.xyz[g.edge[:,1]],axis=1)-1e-12)
                assert 0.<breadth.min()<=breadth.max()<=.04
                safe=margin>=base.MARGIN
                near=safe & wet[g.edge].any(axis=1)
                hold=length*breadth*gap/(.01*g.dry_volume)
                capacity.append(dict(time=t,gap=gap,fixture_total_water=float(owned.sum()),
                                     all_safe_path_capacity=float(hold[safe].sum()),
                                     wet_adjacent_capacity=float(hold[near].sum()),wet_adjacent_edges=int(near.sum())))
                if t==18. and gap==max(GAPS):
                    summary=dict(minimum_path_length=float(length.min()),safe_edges=int(safe.sum()))
    (HERE/"capacity_fixture.json").write_text(json.dumps(capacity,indent=2)+"\n")
    return summary


def check_counters():
    pairs=[("00","01"),("00","10")]
    edges=np.array([[0,1]])
    g=SimpleNamespace(pairs=pairs,edge=edges)
    net=SimpleNamespace(g=g,geo=SimpleNamespace(WET=.001),neck=SimpleNamespace(LENGTH=.02),
                       keys=[tuple(pairs)],engaged=np.array([True]),width=np.array([.01]),area=np.array([1e-4]),
                       enabled=True,full=np.array([True]),current_storage=.001,ends=edges,film_flow=np.array([.02]),
                       dry_fraction=np.array([0.]),hops=np.array([1]),wet=np.array([True,True]))
    rec=Recorder()
    w=np.full(2,.02)
    rec.record(18.5,.005,net,w,w,np.array([0.]),np.array([.01]),np.array([True]),np.array([.03]),
               np.array([.1]),np.array([.1,.1]))
    np.testing.assert_allclose([rec.gross,rec.film_gross],[.03*.005,.02*.005],rtol=0.,atol=1e-16)
    return dict(native_slit_transfer=rec.gross,film_transfer=rec.film_gross)


def main():
    check=dict(filling=[check_filling(h) for h in GAPS],dry_network=check_network(),geometry=check_geometry(),
               separate_counters=check_counters())
    (HERE/"preflight.json").write_text(json.dumps(check,indent=2)+"\n")
    print("Matched filling, conservative debit, dry relay, and route geometry checks passed")


if __name__=="__main__":
    main()
