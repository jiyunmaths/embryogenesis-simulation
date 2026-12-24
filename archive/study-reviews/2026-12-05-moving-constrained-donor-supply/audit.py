"""Replay native slit requests on live graphs and score moving cavity persistence."""
from dataclasses import fields
import json

import numpy as np

import run


def replay_fixtures():
    reports=[]
    for path in sorted((run.HERE/"fixtures").glob("graph-*.npz")):
        step=float(path.stem.split("-")[1])
        refs=run.solver.base.load()
        _,local,model,geo,_=refs
        local.screen.params(model,geo,35.,.8)
        m=run.Motion(step,1.,refs,True)
        m.angle_switched=True
        with np.load(path) as data:
            values={field.name:data[field.name] for field in fields(geo.Contacts)}
            values["pairs"]=list(map(tuple,values["pairs"].tolist()))
            values["dry_volume"]=float(values["dry_volume"])
            g=geo.Contacts(**values)
            net=m.graph(g,data["outer_normals"],data["outer_offsets"])
            net.lift[:]=data["lift"]
            net.age=0.
            edges=data["solve_edges"]
            owned,free=data["owned"],data["free"]
            asked=net.lift[edges].copy()
            _,bad=run.solver.original(net,owned,free,edges)
            assert bad is not None
            outcomes=[]
            for iterations in (12,20):
                net.lift[edges]=0.
                _,bad=run.solver.original(net,owned,free,edges)
                assert bad is None
                lo,hi=0.,1.
                for _ in range(iterations):
                    factor=(lo+hi)/2
                    net.lift[edges]=asked*factor
                    result,bad=run.solver.original(net,owned,free,edges)
                    if bad is None: lo=factor
                    else: hi=factor
                net.lift[edges]=asked*lo*(1.-1e-4)
                result,bad=run.solver.original(net,owned,free,edges)
                assert bad is None
                ids,v=result["free"]
                held=.5*np.bincount(g.edge[result["edge"]].ravel(),
                                     np.repeat(result["store"],2),minlength=len(owned))
                err=float(abs(v+held[ids]-owned[ids]).max(initial=0.))
                assert err<1e-10 and v.min()>=0.
                outcomes.append((lo,v.copy(),result["store"].copy(),err))
            assert abs(outcomes[1][0]-outcomes[0][0])<=2.**-12
            reports.append(dict(file=path.name,original_infeasible=True,lower12=outcomes[0][0],
                                lower20=outcomes[1][0],budget_error=max(v[3] for v in outcomes),
                                max_storage_difference=float(abs(outcomes[0][2]-outcomes[1][2]).max(initial=0.))))
    return reports


def summarize(x,geometry):
    final=x["final_bulk"]
    def score(start,end):
        tail=[r for r in x["tail"] if start<=r["t"]<=end]
        np.testing.assert_allclose([tail[0]["t"],tail[-1]["t"]],[start,end],atol=1e-9,rtol=0.)
        assert len(tail)==round((end-start)/x["hydraulic_dt"])+1
        gate=(not x["neck_failures"] and not x["max_crossing"]
              and all(r["share"]>=.8 and r["label"]==tail[-1]["label"]
                      and (r["clearance"] or 0.)>=run.solver.base.MARGIN for r in tail))
        return gate,min(r["share"] for r in tail)
    tail=score(43.,48.)
    early=score(37.,42.)
    history=[r for r in x["trace"] if r["t"]<31.]+x["tail"]
    peak=max(history,key=lambda r:r["share"])
    return dict(step=x["step"],geometry=geometry,qualified=tail[0],minimum_43_48=tail[1],
                qualified_37_42=early[0],minimum_37_42=early[1],final_share=final["share"],
                final_wet=final["wet"],final_contact=final["label"],final_bulk_pl=final["free"]*run.donor.WATER_PL,
                final_water_pl=final["water"]*run.donor.WATER_PL,peak_share=peak["share"],peak_time=peak["t"],
                **{k:x[k] for k in ("projections","projection_error","min_projection_factor","via_dry_pl",
                                     "external_pl","external_to_final_pl","net_to_final_pl","native_net_water_pl",
                                     "peak_stored_pl","water_salt_error","source_balance_error","reallocated_pl")},
                geometry_states=x.get("distinct_geometries"),slit_rejections=len(x["neck_failures"]),
                exterior_crossings=x["max_crossing"])


def verify(x,old):
    assert x["distinct_geometries"]>1 and not x["frozen_geometry"]
    assert x["division"]==old["division"]
    assert [r for r in x["snapshots"] if r["t"]<=18.]==[r for r in old["snapshots"] if r["t"]<=18.]
    np.testing.assert_allclose([q["t"] for q in x["choices"]],np.arange(18.,48.,.5),atol=1e-9,rtol=0.)
    np.testing.assert_allclose(np.add(x["liquid_end"],x["remap_loss"]),
                               np.add(x["native_budget"],x["externally_added"]),atol=1e-10,rtol=0.)
    np.testing.assert_allclose(x["charged_pl"]-x["released_pl"],x["final_stored_pl"],atol=1e-10,rtol=0.)
    assert max(x["water_salt_error"])<1e-8 and max(x["exchange_error"])<1e-12
    assert x["projection_error"]<1e-10 and x["remap_error"]<1e-12
    assert 0.<=x["via_dry_pl"]<=x["gross_flow_pl"]+1e-10


if __name__=="__main__":
    rows=[]
    for step in run.donor.STEPS:
        old=json.loads((run.SOURCE.parent/"extended"/"maintenance"/"branches"/f"{step:g}-1.json").read_text())
        rows.append(summarize(old,"fixed"))
        p=run.HERE/"moving"/"branches"/f"{step:g}-1.json"
        if p.exists():
            x=json.loads(p.read_text())
            verify(x,old)
            rows.append(summarize(x,"moving"))
    fixtures=replay_fixtures()
    (run.HERE/"summary.json").write_text(json.dumps(dict(live=rows,fixtures=fixtures),
                                                    indent=2,allow_nan=False)+"\n")
    for row in rows:
        print(row["step"],row["geometry"],row["final_share"],row["minimum_43_48"],row["qualified"],
              row["slit_rejections"],row["exterior_crossings"])
    print("fixture replays",len(fixtures))
