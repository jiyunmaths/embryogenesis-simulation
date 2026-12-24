"""Verify fixed geometry, matched histories, donor budgets and persistence."""
import json
import numpy as np

from run import HERE,SOURCE,donor


def summarize(x,mode,geometry):
    step=x["step"]
    tail=x["tail"]
    def window(start,end):
        rows=[r for r in tail if start<=r["t"]<=end]
        np.testing.assert_allclose([rows[0]["t"],rows[-1]["t"]],[start,end],atol=1e-9,rtol=0.)
        assert len(rows)==round((end-start)/x["hydraulic_dt"])+1
        last=rows[-1]["label"]
        gate=(not x["max_crossing"] and not x["neck_failures"]
              and all(r["share"]>=.8 and r["label"]==last and r["clearance"]>=donor.base.MARGIN for r in rows))
        return gate,min(r["share"] for r in rows)
    early,late=window(31.,36.),window(37.,42.)
    final=x["final_bulk"]
    peak=max(x["trace"]+tail,key=lambda r:r["share"])
    return dict(step=step,mode=mode,geometry=geometry,passes_31_36=early[0],minimum_31_36=early[1],
                passes_37_42=late[0],minimum_37_42=late[1],final_share=final["share"],final_wet=final["wet"],
                late_share_and_enclosure=all(r["share"]>=.8 and r["label"]==tail[-1]["label"]
                                            and (r["clearance"] or 0.)>=donor.base.MARGIN
                                            for r in tail if r["t"]>=37.),
                final_contact=final["label"],final_bulk_pl=final["free"]*donor.WATER_PL,
                final_total_pl=final["water"]*donor.WATER_PL,peak_share=peak["share"],peak_share_time=peak["t"],
                **{k:x.get(k) for k in ("via_dry_pl","late_via_dry_pl","net_to_final_pl","external_pl",
                                        "external_to_final_pl","native_net_water_pl","native_support_pl",
                                        "peak_stored_pl","charged_pl","released_pl","final_stored_pl",
                                        "water_salt_error","source_balance_error","reallocated_pl")},
                native_failures=len(x["neck_failures"]),crossings=x["max_crossing"])


def verify(x,old):
    assert x["frozen_geometry"] and x["distinct_geometries"]==1
    assert x["division"]==old["division"]
    assert [r for r in x["snapshots"] if r["t"]<=18.] == [r for r in old["snapshots"] if r["t"]<=18.]
    phase=[r for r in x["snapshots"] if r["t"]>=18.]
    for key in ("n","env_axis","cell_axis","graph_contacts"):
        assert all(r[key]==phase[0][key] for r in phase)
    assert x["reallocated_pl"]==0.
    assert len(x["choices"])==48
    np.testing.assert_allclose([r["t"] for r in x["choices"]],np.arange(18.,42.,.5),atol=1e-9,rtol=0.)
    np.testing.assert_allclose(sum(v for _,v in x["external_by_contact"]),x["external_pl"],atol=1e-10,rtol=0.)
    np.testing.assert_allclose(np.add(x["liquid_end"],x["remap_loss"]),
                               np.add(x["native_budget"],x["externally_added"]),atol=1e-10,rtol=0.)
    np.testing.assert_allclose(x["charged_pl"]-x["released_pl"],x["final_stored_pl"],atol=1e-10,rtol=0.)
    assert max(x["water_salt_error"])<1e-8 and max(x["exchange_error"])<1e-12
    extra=x.get("native_support_pl",0.)
    assert 0.<=extra<x["external_pl"]
    assert 0.<x["external_pl"]-extra<=x["gross_flow_pl"]+1e-10
    assert 0.<=x["via_dry_pl"]<=x["gross_flow_pl"]+1e-10


if __name__=="__main__":
    rows=[]
    for step in donor.STEPS:
        geometry_reference=HERE.parent/"2026-12-05-film-geometry-pressure-controls"/"branches"/f"{step:g}-geometry.json"
        original=json.loads(geometry_reference.read_text())
        rows.append(summarize(original,"none","fixed"))
        for mode in ("film","maintenance"):
            source=SOURCE/("maintenance" if mode=="maintenance" else "")
            old=json.loads((source/"branches"/f"{step:g}-1.json").read_text())
            rows.append(summarize(old,mode,"moving"))
            path=HERE/mode/"branches"/f"{step:g}-1.json"
            if path.exists():
                x=json.loads(path.read_text())
                verify(x,old)
                rows.append(summarize(x,mode,"fixed"))
    (HERE/"summary.json").write_text(json.dumps(dict(live=rows),indent=2,allow_nan=False)+"\n")
    for r in rows:
        print(r["step"],r["geometry"],r["mode"],r["final_share"],r["minimum_37_42"],r["passes_37_42"],r["via_dry_pl"])
