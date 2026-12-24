"""Validate the clamp, matched prefixes and amounts exchanged in the four arms."""
import json
import numpy as np

import run


def fixtures():
    free = np.array([.02,.4,.3,0.])
    wet = np.array([True,True,True,False])
    anchored = np.array([True,True,False,True])
    fixed = np.array([175.,90.,130.,200.])
    normal = run.terminal_heads(free,wet,fixed,anchored,None)
    np.testing.assert_array_equal(run.terminal_heads(free,wet,fixed,anchored,"all"),[175.,90.,130.,0.])
    np.testing.assert_array_equal(run.terminal_heads(free,wet,fixed,anchored,"observed"),[175.,90.,normal[2],0.])
    edges = np.array([[0,1],[0,2]])
    mobility = np.array([.1,.2])
    bulk = np.column_stack((free,free*2.))
    native = np.zeros((4,2))
    native[0,0] = -.005
    old = run.prior.physical_exchange(edges,mobility,free,bulk,native,.025,.005)
    new = run.exchange_at_heads(edges,mobility,normal,free,bulk,native,.025,.005)
    for a,b in zip(old,new,strict=True):
        np.testing.assert_allclose(a,b,rtol=0.,atol=1e-15)
    np.testing.assert_allclose(new[0].sum(axis=0),0.,atol=1e-16,rtol=0.)
    # Prescribing a head cannot maintain an emptied donor volume.
    np.testing.assert_allclose(abs(new[1]).sum(),.015,atol=1e-16,rtol=0.)
    return dict(donor_maximum_spend=float(abs(new[1]).sum()),
                uses_actual_wet_mask=True,reproduces_live_physical_step=True)


def windows(x):
    def score(start,stop):
        rows = [v for v in x["tail"] if start<=v["t"]<=stop]
        np.testing.assert_allclose([rows[0]["t"],rows[-1]["t"]],[start,stop],atol=1e-9,rtol=0.)
        assert len(rows)==round((stop-start)/x["hydraulic_dt"])+1
        label = rows[-1]["label"]
        pass_gate = (not x["max_crossing"] and not x["neck_failures"]
                     and all(v["share"]>=.8 and v["label"]==label and v["clearance"]>=run.base.MARGIN for v in rows))
        return pass_gate,min(v["share"] for v in rows)
    return score(31.,36.),score(37.,42.)


def summarize(x):
    early,late = windows(x)
    hist = x["inventory_trace"]
    last = [q for q in hist if q["t"]>=37.]
    end = x["final_bulk"]
    return dict(intervention=x.get("intervention","live"),step=x["step"],via_dry_pl=x["via_dry_pl"],
                late_via_dry_pl=x.get("late_via_dry_pl",x["via_dry_pl"]-last[0]["dry_transfer_pl"]),
                gross_flow_pl=x["gross_flow_pl"],net_to_final_pl=x["net_to_final_pl"],
                peak_stored_pl=x["peak_stored_pl"],final_stored_pl=x["final_stored_pl"],
                dry_flow_time=x["dry_flow_time"],peak_gap_nm=x["peak_gap_nm"],peak_aspect=x["peak_aspect"],
                late_gap_nm=float(np.median([q["median_conducting_nm"] for q in last])),
                late_completed_routes=float(np.mean([q["completed_routes"] for q in last])),
                peak_complete_routes=x["peak_complete_routes"],
                final_share=end["share"],final_contact=end["label"],final_wet=end["wet"],
                final_bulk_pl=end["free"]*run.WATER_PL, final_total_pl=end["water"]*run.WATER_PL,
                passes_31_36=early[0],minimum_31_36=early[1],passes_37_42=late[0],minimum_37_42=late[1],
                native_failures=len(x["neck_failures"]),crossings=x["max_crossing"],
                water_salt_error=x["water_salt_error"],charged_pl=x["charged_pl"],released_pl=x["released_pl"],
                contact_remap_pl=x["reallocated_pl"],distinct_geometries=x.get("distinct_geometries"),
                initial_heads=len(x.get("initial_film_heads",[])),
                relay_with_initially_unanchored_pl=x.get("relay_with_unanchored_pl"),
                fallback_pa=x.get("median_fallback_pa"))


def verify(x,base):
    assert x["division"]==base["division"]
    assert [row for row in x["snapshots"] if row["t"]<=18.] == [row for row in base["snapshots"] if row["t"]<=18.]
    assert len(x["choices"])==48
    np.testing.assert_allclose([r["t"] for r in x["choices"]],np.arange(18.,42.,.5),rtol=0.,atol=1e-9)
    assert max(x["water_salt_error"])<1e-8 and max(x["exchange_error"])<1e-12
    assert x["remap_error"]<1e-12
    assert 0.<=x["via_dry_pl"]<=x["gross_flow_pl"]+1e-12
    np.testing.assert_allclose(x["charged_pl"]-x["released_pl"],x["final_stored_pl"],rtol=0.,atol=1e-10)
    frozen,clamp = run.ARMS[x["intervention"]]
    assert (x["distinct_geometries"]==1)==frozen
    if frozen:
        phase = [row for row in x["snapshots"] if row["t"]>=18.]
        for key in ("n","env_axis","cell_axis","graph_contacts"):
            assert all(r[key]==phase[0][key] for r in phase)
        assert x["reallocated_pl"]==0.
    if clamp:
        assert 0.<=x["relay_with_unanchored_pl"]<=x["via_dry_pl"]+1e-12
    samples = [q for q in x["inventory_trace"] if q["t"]>=37.]
    # Half-unit samples include the outgoing first microstep. The local
    # accumulator starts at the beginning of that step.
    first_step = x["late_via_dry_pl"]-(x["via_dry_pl"]-samples[0]["dry_transfer_pl"])
    assert -1e-12<=first_step<=samples[1]["dry_transfer_pl"]-samples[0]["dry_transfer_pl"]+1e-10


def reservoir_check():
    path = run.HERE/"reservoir_fixture.json"
    if not path.exists():
        return []
    rows = json.loads(path.read_text())
    assert len(rows)==4
    for r in rows:
        assert max(map(abs,r["balance_error"]))<1e-10
        if r["mode"]=="finite":
            assert r["external_water_in_pl"]==r["external_water_out_pl"]==0.
            comparison = json.loads((run.HERE/"branches"/f"{r['step']:g}-both.json").read_text())
            sample = next(q for q in comparison["inventory_trace"] if q["t"]==19.)
            # The panel's half-unit sample includes the first outgoing
            # microstep, while the fixture ends at the boundary.
            np.testing.assert_allclose(r["dry_flow_pl"],sample["dry_transfer_pl"],rtol=.005,atol=1e-8)
        else:
            assert r["external_water_in_pl"]>0. and r["external_water_out_pl"]>0.
    return rows


if __name__=="__main__":
    summary = []
    for step in run.sparse.STEPS:
        base = json.loads((run.SOURCE.parent/"branches"/f"{step:g}-1.json").read_text())
        summary.append(summarize(base))
        candidates = []
        for arm in run.ARMS:
            p = run.HERE/"branches"/f"{step:g}-{arm}.json"
            if p.exists():
                x = json.loads(p.read_text())
                verify(x,base)
                candidates.append(x)
                summary.append(summarize(x))
        if len(candidates)>1:
            assert all(x["initial_film_heads"]==candidates[0]["initial_film_heads"] for x in candidates)
    (run.HERE/"summary.json").write_text(json.dumps(dict(fixtures=fixtures(),live=summary,reservoir=reservoir_check()),
                                                    indent=2,allow_nan=False)+"\n")
    for r in summary:
        print(r["step"],r["intervention"],r["via_dry_pl"],r["late_via_dry_pl"],r["final_share"],r["passes_37_42"])
