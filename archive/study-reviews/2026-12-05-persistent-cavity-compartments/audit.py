"""Check conversion to an independent compartment and live persistence budgets."""
from dataclasses import fields,replace
import json
import sys
from types import SimpleNamespace

import numpy as np

import run


def fixture():
    refs=run.donor.base.load()
    _,local,model,geo,_=refs
    local.screen.params(model,geo,35.,.8)
    path=run.HERE.parent/"2026-12-05-moving-constrained-donor-supply"/"fixtures"/"graph-0.5-0.npz"
    with np.load(path) as data:
        values={f.name:data[f.name] for f in fields(geo.Contacts)}
        values["pairs"]=list(map(tuple,values["pairs"].tolist()))
        values["dry_volume"]=float(values["dry_volume"])
        source=geo.Contacts(**values)
        normals=data["outer_normals"]
        offsets=data["outer_offsets"]
    index=int(np.argmax(source.areas))
    keep=np.arange(len(source.pairs))!=index
    mapping=np.full(len(keep),-1,dtype=int)
    mapping[keep]=np.arange(keep.sum())
    edge_keep=keep[source.edge].all(axis=1)
    dest=replace(source,**{name:getattr(source,name)[keep].copy() for name in
                           ("xyz","normals","cells","areas","rim","outer_base","outer_slope")})
    dest.pairs=[key for i,key in enumerate(source.pairs) if i!=index]
    dest.edge=mapping[source.edge[edge_keep]]
    for name in ("length","z","d"):
        setattr(dest,name,getattr(source,name)[edge_keep].copy())
    registry=run.Registry()
    run.moving_geo=geo
    run.current=SimpleNamespace(registry=registry,bounds=(normals,offsets),
                                record=SimpleNamespace(directed_inflow={}),donor_water={})
    mapper=run.Remap(geo.remap,geo,lambda:True,.01,lambda:30.)
    original=np.zeros((len(source.pairs),2))
    original[index]=(.25,.35)
    before_names=source.pairs.copy()
    persistent=registry.identity(source.pairs[index])
    new,lost=mapper(source,dest,original)
    j=dest.pairs.index(persistent)
    np.testing.assert_array_equal(new[j],original[index])
    np.testing.assert_allclose(new.sum(axis=0),original[index],rtol=0.,atol=1e-14)
    np.testing.assert_array_equal(lost,[0.,0.])
    assert np.count_nonzero(new[:,0])==1 and source.pairs==before_names
    assert registry.events[0]["recipients"]==1
    assert persistent==registry.identity(dest.pairs[j])
    assert registry.identity(before_names[index])!=persistent
    # Exercise a real, water-limited slit incident to the retained compartment.
    motion=run.Motion(.5,1.,refs,True)
    motion.angle_switched=True
    net=motion.graph(dest,normals,offsets)
    owned=np.full(len(dest.pairs),.02)
    owned[j]=.25
    candidates=np.flatnonzero((dest.edge==j).any(axis=1)&net.support)
    outcomes=[]
    for e in candidates:
        edge=np.array([e])
        net.lift[e]=1.
        _,bad=run.moving.solver.original(net,owned,owned,edge)
        if bad is None: continue
        for iterations in (12,20):
            net.lift[e]=0.
            _,bad=run.moving.solver.original(net,owned,owned,edge)
            assert bad is None
            lo,hi=0.,1.
            for _ in range(iterations):
                factor=(lo+hi)/2.
                net.lift[e]=factor
                _,bad=run.moving.solver.original(net,owned,owned,edge)
                if bad is None: lo=factor
                else: hi=factor
            net.lift[e]=lo*(1.-1e-4)
            accepted,bad=run.moving.solver.original(net,owned,owned,edge)
            assert bad is None and accepted["store"].sum()>0.
            nodes,volume=accepted["free"]
            held=.5*np.bincount(dest.edge[accepted["edge"]].ravel(),
                               np.repeat(accepted["store"],2),minlength=len(owned))
            error=float(abs(volume+held[nodes]-owned[nodes]).max(initial=0.))
            assert error<1e-10 and volume.min()>=0.
            outcomes.append(dict(iterations=iterations,lower=lo,error=error,
                                 storage=float(accepted["store"].sum())))
        assert abs(outcomes[1]["lower"]-outcomes[0]["lower"])<=2.**-12
        break
    assert len(outcomes)==2
    before=registry.ghosts[persistent]["xyz"].copy()
    transform=np.diag([1.02,.99,1.])
    registry.advect(transform)
    np.testing.assert_allclose(registry.ghosts[persistent]["xyz"],before@transform,rtol=0.,atol=1e-14)
    return dict(converted_water=.25,converted_salt=.35,recipient_count=1,identity_preserved=True,
                source_graph_preserved=True,advection_checked=True,independent_slit=outcomes)


def score(x,start,end):
    tail=[r for r in x["tail"] if start<=r["t"]<=end]
    np.testing.assert_allclose([tail[0]["t"],tail[-1]["t"]],[start,end],atol=1e-9,rtol=0.)
    assert len(tail)==round((end-start)/x["hydraulic_dt"])+1
    label=tail[-1]["label"]
    gate=(not x["neck_failures"] and not x["max_crossing"]
          and all(r["share"]>=.8 and r["label"]==label
                  and (r["clearance"] or 0.)>=run.donor.base.MARGIN for r in tail))
    return gate,min(r["share"] for r in tail)


def verify(x,baseline):
    assert x["division"]==baseline["division"]
    assert [r for r in x["snapshots"] if r["t"]<=18.]==[r for r in baseline["snapshots"] if r["t"]<=18.]
    first=min(e["t"] for e in x["persistent_events"])
    assert [r for r in x["snapshots"] if r["t"]<first]==[r for r in baseline["snapshots"] if r["t"]<first]
    assert x["distinct_geometries"]>1
    assert max(x["water_salt_error"])<1e-8 and max(x["exchange_error"])<1e-12
    assert x["compartment_remap_error"]<1e-12 and x["projection_error"]<1e-10
    np.testing.assert_allclose(np.add(x["liquid_end"],x["remap_loss"]),
                               np.add(x["native_budget"],x["externally_added"]),atol=1e-10,rtol=0.)
    np.testing.assert_allclose(x["charged_pl"]-x["released_pl"],x["final_stored_pl"],atol=1e-10,rtol=0.)
    assert all(e["recipients"]==1 for e in x["persistent_events"])
    identity={tuple(a):tuple(b) for a,b in x["identity_map"]}
    for r in x["tail"]:
        raw=tuple(r["physical_label"]) if r["physical_label"] else None
        future=[e for e in x["persistent_events"] if tuple(e["old_contact"])==raw and r["t"]<e["t"]]
        expected=min(future,key=lambda e:e["t"])["compartment"] if future else list(identity.get(raw,raw)) if raw else None
        assert expected==r["label"]


if __name__=="__main__":
    checks=fixture()
    rows=[]
    for step in run.donor.STEPS:
        p=run.HERE/"qualified"/"persistent"/"branches"/f"{step:g}-1.json"
        if not p.exists(): continue
        x=json.loads(p.read_text())
        old=json.loads((run.SOURCE.parent/"moving"/"branches"/f"{step:g}-1.json").read_text())
        verify(x,old)
        gate,minimum=score(x,43.,48.)
        early_gate,early_min=score(x,37.,42.)
        end=x["final_bulk"]
        late=[r for r in x["tail"] if r["t"]>=43.]
        history=[r for r in x["trace"] if r["t"]<31.]+x["tail"]
        peak=max(history,key=lambda r:r["share"])
        rows.append(dict(step=step,qualified=gate,minimum_43_48=minimum,final_share=end["share"],
                         final_id=end["label"],final_wet=end["wet"],independent_final=x["independent_final"],
                         final_bulk_pl=end["free"]*run.donor.WATER_PL,final_total_pl=end["water"]*run.donor.WATER_PL,
                         qualified_37_42=early_gate,minimum_37_42=early_min,
                         independent_count=x["independent_count"],conversion_events=x["persistent_events"],
                         source_balance_error=x["source_balance_error"],water_salt_error=x["water_salt_error"],
                         via_dry_pl=x["via_dry_pl"],external_pl=x["external_pl"],net_to_final_pl=x["net_to_final_pl"],
                         external_to_final_pl=x["external_to_final_pl"],native_rejections=len(x["neck_failures"]),
                         exterior_crossings=x["max_crossing"],projections=x["projections"],
                         peak_share=peak["share"],peak_time=peak["t"],
                         minimum_43_48_clearance=min(r["clearance"] for r in late),
                         distinct_geometries=x["distinct_geometries"],
                         compartment_remap_error=x["compartment_remap_error"]))
    if "--complete" in sys.argv:
        assert len(rows)==len(run.donor.STEPS),"Missing completed timestep branch"
    (run.HERE/"summary.json").write_text(json.dumps(dict(fixtures=checks,live=rows),indent=2,allow_nan=False)+"\n")
    print(json.dumps(checks))
    for r in rows:
        print(r["step"],r["qualified"],r["minimum_43_48"],r["final_share"],r["independent_final"],
              r["native_rejections"],r["exterior_crossings"])
