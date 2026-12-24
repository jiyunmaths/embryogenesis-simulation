"""Separate complete legacy traces from incomplete event-aligned tests."""
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("event_audit_driver",HERE/"run.py")
run=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=run
spec.loader.exec_module(run)


def main():
    traced=[]
    for step in run.TraceSteps:
        x=json.loads((HERE/"traces"/f"{step:g}.json").read_text())
        original=json.loads((run.SOURCE/"replay/branches"/f"{step:g}.json").read_text())
        replay=json.loads((HERE/"replay/branches"/f"{step:g}.json").read_text())
        assert x["reference_match"] and replay==original
        first_film=next(e for e in x["events"] if e["t"]>=43.5 and e["state"]["film"])
        first_donor=next(e for e in x["events"] if e["t"]>=43.5 and e["state"]["donors"])
        np.testing.assert_allclose([first_film["t"],first_donor["t"]],
                                  [43.5+step,43.5+2*step],rtol=0.,atol=1e-10)
        assert first_donor["donor_details"][0]["name"]==["000110","001100"]
        assert max(r["native_open"] for r in x["rates"])==0
        traced.append(dict(step=step,exact_reference_match=True,first_film=first_film["t"],
            first_donor=first_donor["t"],events=len(x["events"]),native_open_max=0))
    aligned=[]
    for step,tolerance in ((.005,1e-6),(.0025,1e-6),(.00125,1e-6),(.0025,5e-7)):
        path=HERE/"aligned"/f"{step:g}-{tolerance:g}.json"
        x=json.loads(path.read_text())
        previous=json.loads((HERE/"before-checkpoints"/path.name).read_text())
        assert x["micro"]==previous["micro"] and x["boundaries"]==previous["boundaries"]
        assert not x["complete"] and not x["qualified"]
        assert x["checkpoint_sha256"]==run.common.digest(HERE/"common_state.pkl")
        assert len(x["micro"])==x["accepted_steps"]
        assert x["native_rejections"]==0 and x["exterior_crossings"]==0
        assert max(abs(v) for v in x["budget_error"])<1e-10
        assert abs(x["film_ledger_error"])<1e-10
        assert all(e["width"]<=tolerance*(1.+1e-9) for e in x["brackets"])
        assert all(e["external_added"]==0. and e["budget_error"]<1e-12
                   and e["iterations"]<=128 for e in x["zero_events"])
        f=x["failure"]
        assert f["kind"]=="localized_event_chattering" and f["changes"]>=32
        assert f["cluster_span"]<=.001 and len(f["cluster"])==64
        assert max(r["t"] for r in x["micro"]+x["zero_rows"])<48.
        aligned.append(dict(step=step,event_tolerance=tolerance,complete=False,
            t48_outcome="unassessed",stop_time=f["t"],guard=f["guard"],name=f["name"],
            guard_changes=f["changes"],cluster_span=f["cluster_span"],
            minimum_observed_share=x["minimum_share"],accepted_steps=x["accepted_steps"],
            budget_error=x["budget_error"],film_ledger_error=x["film_ledger_error"],
            maximum_zero_iterations=max(e["iterations"] for e in x["zero_events"]),
            native_rejections=x["native_rejections"],exterior_crossings=x["exterior_crossings"]))
    probes=json.loads((HERE/"probe-summary.json").read_text())
    assert len(probes)==4
    for x in probes:
        assert x["rollback_exact"] and x["trial_repeated"] and x["trial_external_water"]>0.
        assert len(x["probes"])==12
        for p in x["probes"]:
            assert p["inventory_balance"]<1e-12
            assert p["free_rate"]>0. if p["side"]<0 else p["free_rate"]<0.
            assert p["without_source_free_rate"]>0. if p["side"]<0 else p["without_source_free_rate"]<0.
            assert p["donor"]==(p["side"]>0)
        a,b=[p["free_rate"] for p in x["probes"] if p["epsilon"]==1e-9 and p["side"]<0]
        c,d=[p["free_rate"] for p in x["probes"] if p["epsilon"]==1e-9 and p["side"]>0]
        assert abs(a-b)/abs(b)<1e-4 and abs(c-d)/abs(d)<1e-4
    run.common.write(HERE/"summary.json",dict(traced=traced,aligned=aligned,
        rollback_checked=4,local_probe_count=48,opposing_drift_signs_confirmed=True,
        event_alignment_resolves_sensitivity=False,t48_cavity_outcome="unassessed"))
    for x in aligned:
        print(x["step"],x["event_tolerance"],x["stop_time"],x["name"],x["guard_changes"],x["t48_outcome"])
    print("Four exact trace replays; four repeated rollback fixtures; 48 two-sided local probes")


if __name__=="__main__": main()
