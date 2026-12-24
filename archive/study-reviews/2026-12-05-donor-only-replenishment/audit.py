"""Verify donor-only eligibility, independent budgets, prefixes and cavity scores."""
import json

import numpy as np

import run


def fixtures():
    film_delta = np.array([[-.03,-.08],[.05,.10],[-.02,-.02],[0.,0.]])
    before = np.array([[.1,.2],[.2,.5],[.1,.3],[.1,.2]])
    full = run.feed_pockets(film_delta,before,.025,1.)
    half = run.feed_pockets(film_delta,before,.025,.5)
    np.testing.assert_allclose(full[:,0],[.03,0.,.02,0.],rtol=0.,atol=1e-14)
    np.testing.assert_array_equal(half,full*.5)
    np.testing.assert_array_equal(full[[1,3]],np.zeros((2,2)))
    np.testing.assert_allclose(full[[0,2],1]/full[[0,2],0],(before[[0,2],1]+.025)/(before[[0,2],0]+.025))
    return dict(eligible=[0,2],full_water=float(full[:,0].sum()),half_water=float(half[:,0].sum()),
                recipient_input=float(full[1,0]),zero_net_input=float(full[3,0]))


def windows(x):
    def score(start,stop):
        rows = [r for r in x["tail"] if start<=r["t"]<=stop]
        np.testing.assert_allclose([rows[0]["t"],rows[-1]["t"]],[start,stop],atol=1e-9,rtol=0.)
        assert len(rows)==round((stop-start)/x["hydraulic_dt"])+1
        label = rows[-1]["label"]
        return (not x["max_crossing"] and not x["neck_failures"]
                and all(r["share"]>=.8 and r["label"]==label and r["clearance"]>=run.base.MARGIN for r in rows),
                min(r["share"] for r in rows))
    return score(31.,36.),score(37.,42.)


def summarize(x):
    early,late = windows(x)
    hist = [r for r in x["inventory_trace"] if r["t"]>=37.]
    last = x["final_bulk"]
    peak = max(x["trace"]+x["tail"],key=lambda r:r["share"])
    onset = None
    if late[0]:
        trace = [r for r in x["trace"] if r["t"]<31.]+x["tail"]
        invalid = max((i for i,r in enumerate(trace) if r["share"]<.8 or r["label"]!=last["label"]
                      or (r["clearance"] or 0.)<run.base.MARGIN),default=-1)
        onset = trace[invalid+1]["t"]
    return dict(step=x["step"],fraction=x.get("fraction",0.),maintenance=x.get("maintenance",False),
                native_support_pl=x.get("native_support_pl",0.),passes_31_36=early[0],passes_37_42=late[0],
                min_share_31_36=early[1],min_share_37_42=late[1],sustained_onset=onset,
                final_share=last["share"],final_bulk_pl=last["free"]*run.WATER_PL,
                final_total_water_pl=last["water"]*run.WATER_PL,final_wet=last["wet"],final_contact=last["label"],
                peak_share=peak["share"],peak_share_time=peak["t"],
                via_dry_pl=x["via_dry_pl"],late_via_dry_pl=x.get("late_via_dry_pl",x["via_dry_pl"]-hist[0]["dry_transfer_pl"]),
                net_to_final_pl=x["net_to_final_pl"],gross_flow_pl=x["gross_flow_pl"],
                peak_stored_pl=x["peak_stored_pl"],final_stored_pl=x["final_stored_pl"],
                charged_pl=x["charged_pl"],released_pl=x["released_pl"],
                peak_gap_nm=x["peak_gap_nm"],dry_flow_time=x["dry_flow_time"],
                late_median_conducting_film_nm=float(np.median([r["median_conducting_nm"] for r in hist])),
                late_mean_completed_routes=float(np.mean([r["completed_routes"] for r in hist])),
                external_pl=x.get("external_pl",0.),late_external_pl=x.get("late_external_pl",0.),
                external_to_final_pl=x.get("external_to_final_pl",0.),native_net_water_pl=x.get("native_net_water_pl"),
                distinct_donors=len(x.get("external_by_contact",[])),max_donors=x.get("max_donors",0),
                peak_supply_rate_pl_per_unit=x.get("peak_supply_rate_pl_per_unit",0.),
                native_failures=len(x["neck_failures"]),crossings=x["max_crossing"],
                water_salt_error=x["water_salt_error"],source_balance_error=x.get("source_balance_error"),
                reallocated_pl=x["reallocated_pl"])


def verify(x,baseline):
    assert x["division"]==baseline["division"]
    assert [r for r in x["snapshots"] if r["t"]<=18.]==[r for r in baseline["snapshots"] if r["t"]<=18.]
    assert 18.<=x["first_feed"]<42.
    np.testing.assert_allclose([z["t"] for z in x["choices"]],np.arange(18.,42.,.5),atol=1e-9,rtol=0.)
    assert max(x["water_salt_error"])<1e-8 and max(x["exchange_error"])<1e-12 and x["remap_error"]<1e-12
    assert 0.<=x["via_dry_pl"]<=x["gross_flow_pl"]+1e-12
    maintenance = x.get("native_support_pl",0.)
    assert 0.<=maintenance<x["external_pl"]
    assert 0.<x["external_pl"]-maintenance<=x["gross_flow_pl"]*x["fraction"]+1e-12
    assert 0.<=x["external_to_final_pl"]<=x["external_pl"]
    assert all(v>0. for _,v in x["external_by_contact"])
    np.testing.assert_allclose(sum(v for _,v in x["external_by_contact"]),x["external_pl"],atol=1e-10,rtol=0.)
    np.testing.assert_allclose(x["charged_pl"]-x["released_pl"],x["final_stored_pl"],atol=1e-10,rtol=0.)
    np.testing.assert_allclose(np.add(x["liquid_end"],x["remap_loss"]),
                               np.add(x["native_budget"],x["externally_added"]),atol=1e-10,rtol=0.)
    assert 0.<=x["late_external_pl"]<=x["external_pl"]
    assert 0.<=x["late_via_dry_pl"]<=x["via_dry_pl"]


if __name__=="__main__":
    rows = []
    for step in run.STEPS:
        baseline = json.loads((run.SOURCE.parent/"branches"/f"{step:g}-1.json").read_text())
        rows.append(summarize(baseline))
        for frac in run.FRACTIONS:
            path = run.HERE/"branches"/f"{step:g}-{frac:g}.json"
            if path.exists():
                result = json.loads(path.read_text())
                verify(result,baseline)
                rows.append(summarize(result))
        optional = run.HERE/"maintenance"/"branches"/f"{step:g}-1.json"
        if optional.exists():
            result = json.loads(optional.read_text())
            if result.get("maintenance"):
                verify(result,baseline)
                rows.append(summarize(result))
    (run.HERE/"summary.json").write_text(json.dumps(dict(fixtures=fixtures(),live=rows),
                                                    indent=2,allow_nan=False)+"\n")
    for r in rows:
        print(r["step"],r["fraction"],r["maintenance"],r["external_pl"],r["via_dry_pl"],r["final_share"],r["passes_37_42"])
