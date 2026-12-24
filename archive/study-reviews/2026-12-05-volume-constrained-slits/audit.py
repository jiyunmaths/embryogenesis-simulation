"""Independently replay failed slit states and score the qualified late window."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

import run


class Captured(Exception):
    pass


def fixture_audit(step):
    donor=run.fixed.donor
    refs=donor.base.load()
    _,_,model,geo,_=refs
    active=None
    capture=None

    class AtSwitch(run.fixed.FrozenMotion):
        def rates(self,*args):
            nonlocal capture
            if self.angle_switched:
                capture=(self.net.g,self.net.normals.copy(),self.net.offsets*self.geo.R0)
                raise Captured()
            return super().rates(*args)

    active=AtSwitch(step,1.,refs,True)
    with patch.object(model,"hydraulic",active.hydraulics),patch.object(model,"move",active.move), \
         patch.object(model,"pocket_readout",active.readout),patch.object(donor.base,"rates",active.rates):
        try:
            model.run(donor.prior.SEED,"full",step,end=19.)
        except Captured:
            pass
    assert capture is not None
    (run.HERE/f"geometry-{step:g}.json").write_text(json.dumps(
        dict(pairs=capture[0].pairs,contacts=len(capture[0].pairs)))+"\n")
    reports=[]
    for path in sorted((run.HERE/"fixtures").glob(f"{step:g}-*.npz")):
        with np.load(path) as pack:
            active.modes={}
            active.blocked=set()
            active.geometry_hashes.clear()
            net=active.graph(*capture)
            net.lift[:]=pack["all_lift"]
            edges=pack["edges"]
            asked=pack["lift"]
            net.lift[edges]=asked
            free,owned=pack["free"],pack["owned"]
            _,bad=run.original(net,owned,free,edges)
            assert bad is not None
            outcomes=[]
            for iterations in (12,20):
                lo,hi=0.,1.
                net.lift[edges]=0.
                _,bad=run.original(net,owned,free,edges)
                assert bad is None
                for _ in range(iterations):
                    mid=(lo+hi)/2
                    net.lift[edges]=asked*mid
                    _,bad=run.original(net,owned,free,edges)
                    if bad is None: lo=mid
                    else: hi=mid
                net.lift[edges]=asked*lo*(1.-1e-4)
                accepted,bad=run.original(net,owned,free,edges)
                assert bad is None
                nodes,vol=accepted["free"]
                storage=.5*np.bincount(net.g.edge[accepted["edge"]].ravel(),
                                       np.repeat(accepted["store"],2),minlength=len(owned))
                np.testing.assert_allclose(vol+storage[nodes],owned[nodes],rtol=0.,atol=1e-10)
                assert (vol>=0.).all()
                outcomes.append((lo,vol.copy(),accepted["store"].copy()))
            assert abs(outcomes[1][0]-outcomes[0][0])<=2.**-12
            reports.append(dict(step=step,file=path.name,original_infeasible=True,lower12=outcomes[0][0],
                                lower20=outcomes[1][0],
                                max_free_difference=float(abs(outcomes[1][1]-outcomes[0][1]).max()),
                                max_storage_difference=float(abs(outcomes[1][2]-outcomes[0][2]).max())))
    (run.HERE/f"fixture-audit-{step:g}.json").write_text(json.dumps(reports,indent=2)+"\n")
    return reports


def results():
    rows=[]
    for step in run.fixed.donor.STEPS:
        p=run.HERE/"maintenance"/"branches"/f"{step:g}-1.json"
        if not p.exists(): continue
        x=json.loads(p.read_text())
        old=json.loads((run.SOURCE.parent/"maintenance"/"branches"/f"{step:g}-1.json").read_text())
        assert x["division"]==old["division"]
        assert [r for r in x["snapshots"] if r["t"]<=18.]==[r for r in old["snapshots"] if r["t"]<=18.]
        assert not x["neck_failures"] and x["distinct_geometries"]==1 and x["reallocated_pl"]==0.
        assert x["projection_error"]<1e-10
        np.testing.assert_allclose(x["charged_pl"]-x["released_pl"],x["final_stored_pl"],atol=1e-10,rtol=0.)
        np.testing.assert_allclose(np.add(x["liquid_end"],x["remap_loss"]),
                                   np.add(x["native_budget"],x["externally_added"]),atol=1e-10,rtol=0.)
        assert max(x["water_salt_error"])<1e-8 and max(x["exchange_error"])<1e-12
        late=[r for r in x["tail"] if r["t"]>=37.]
        np.testing.assert_allclose([late[0]["t"],late[-1]["t"]],[37.,42.],atol=1e-9,rtol=0.)
        assert len(late)==round(5./x["hydraulic_dt"])+1
        final=x["final_bulk"]
        gate=(not x["max_crossing"] and all(r["share"]>=.8 and r["label"]==final["label"]
              and r["clearance"]>=run.base.MARGIN for r in late))
        rows.append(dict(step=step,qualified=gate,min_late_share=min(r["share"] for r in late),
                         final_share=final["share"],final_wet=final["wet"],final_contact=final["label"],
                         min_late_clearance=min((r["clearance"] for r in late if r["clearance"] is not None),default=None),
                         **{k:x[k] for k in ("projections","unconstrained_solves","min_projection_factor",
                                             "projection_error","via_dry_pl","late_via_dry_pl","external_pl",
                                             "net_to_final_pl","external_to_final_pl","native_net_water_pl",
                                             "water_salt_error","source_balance_error","peak_stored_pl")},
                         native_failures=len(x["neck_failures"]),crossings=x["max_crossing"]))
    return rows


def extension_results():
    rows=[]
    for step in run.fixed.donor.STEPS:
        path=run.HERE/"extended"/"maintenance"/"branches"/f"{step:g}-1.json"
        if not path.exists(): continue
        x=json.loads(path.read_text())
        old=json.loads((run.HERE/"maintenance"/"branches"/f"{step:g}-1.json").read_text())
        assert [r for r in x["snapshots"] if r["t"]<=42.]==old["snapshots"]
        assert not x["neck_failures"] and x["distinct_geometries"]==1 and x["reallocated_pl"]==0.
        np.testing.assert_allclose(np.add(x["liquid_end"],x["remap_loss"]),
                                   np.add(x["native_budget"],x["externally_added"]),atol=1e-10,rtol=0.)
        np.testing.assert_allclose(x["charged_pl"]-x["released_pl"],x["final_stored_pl"],atol=1e-10,rtol=0.)
        tail=[r for r in x["tail"] if r["t"]>=43.]
        np.testing.assert_allclose([tail[0]["t"],tail[-1]["t"]],[43.,48.],atol=1e-9,rtol=0.)
        assert len(tail)==round(5./x["hydraulic_dt"])+1
        final=x["final_bulk"]
        gate=(not x["max_crossing"] and all(r["share"]>=.8 and r["label"]==final["label"]
                                          and r["clearance"]>=run.base.MARGIN for r in tail))
        history=[r for r in x["trace"] if r["t"]<31.]+x["tail"]
        failing=[i for i,r in enumerate(history) if r["share"]<.8 or r["label"]!=final["label"]
                 or (r["clearance"] or 0.)<run.base.MARGIN]
        onset=history[max(failing,default=-1)+1]["t"] if gate else None
        rows.append(dict(step=step,qualified=gate,min_late_share=min(r["share"] for r in tail),
                         final_share=final["share"],final_wet=final["wet"],final_contact=final["label"],
                         min_late_clearance=min(r["clearance"] for r in tail),
                         onset=onset,projections=x["projections"],projection_error=x["projection_error"],
                         water_salt_error=x["water_salt_error"],external_pl=x["external_pl"],
                         via_dry_pl=x["via_dry_pl"],native_failures=0,crossings=x["max_crossing"]))
    return rows


if __name__=="__main__":
    import sys
    if "--fixtures" in sys.argv:
        with ProcessPoolExecutor(max_workers=2) as pool:
            list(pool.map(fixture_audit,run.fixed.donor.STEPS))
    payload=dict(live=results(),extension=extension_results())
    reports=[]
    for p in sorted(run.HERE.glob("fixture-audit-*.json")):
        reports.extend(json.loads(p.read_text()))
    payload["fixtures"]=reports
    (run.HERE/"summary.json").write_text(json.dumps(payload,indent=2,allow_nan=False)+"\n")
    print(json.dumps(payload,indent=2))
