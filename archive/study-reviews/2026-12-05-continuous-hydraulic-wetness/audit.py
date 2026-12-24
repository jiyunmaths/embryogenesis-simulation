"""Audit continuous-wetness replays, reporting independence and refinement."""
from argparse import ArgumentParser
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("continuous_wetness_audit",HERE/"run.py")
run=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=run
spec.loader.exec_module(run)


def observations(x):
    return {round(r["t"],9):r for r in x["micro"]+x["boundaries"]}


def physical_amounts(x):
    converted={tuple(e["compartment"]):("retained",e["t"],*e["old_contact"])
               for e in x["persistent_events"]}
    return {converted.get(tuple(key),tuple(key)):np.asarray(v) for key,v in zip(x["pairs"],x["fluid"],strict=True)}


def crossings(x):
    answer={}
    for name in ("000110/001100","000001/001100"):
        count=0
        previous=None
        frame=None
        for row in x["guard_trace"]:
            tick=round(float(np.floor(2.*row["t"]+1e-9)/2.),8)
            value=row["critical_free"].get(name)
            if tick!=frame or value is None:
                previous=None
                frame=tick
            if value is not None:
                current=value>=.001
                count+=int(previous is not None and current!=previous)
                previous=current
        answer[name]=count
    return answer


def verify(x):
    assert x["law"]=="continuous_patch_ports_v3_shared_pressure"
    assert x["checkpoint_sha256"]==run.common.digest(HERE/"common_state.pkl")
    assert x["aperture_intervals"]==256 and x["start"]==43. and x["end"]==48.
    assert len(x["micro"])==round(5./x["step"])
    np.testing.assert_allclose([r["t"] for r in x["micro"]],43.+np.arange(len(x["micro"]))*x["step"],rtol=0.,atol=1e-10)
    np.testing.assert_allclose([r["t"] for r in x["boundaries"]],np.arange(43.5,48.1,.5),rtol=0.,atol=1e-10)
    assert max(abs(v) for v in x["budget_error"])<1e-10 and abs(x["film_ledger_error"])<1e-10
    assert x["inventory_error"]<1e-9 and max(x["exchange_error"])<1e-12
    assert x["maximum_port_error"]<1e-8
    rows=x["micro"]+x["boundaries"]
    identity=rows[0]["label"]
    gate=not x["maximum_crossing"] and not x["native_rejections"] and all(
        r["share"]>=.8 and r["label"]==identity and r["clearance"]>=run.donor.base.MARGIN for r in rows)
    assert bool(gate)==x["qualified"]
    return dict(step=x["step"],complete=True,qualified=bool(gate),minimum_share=min(r["share"] for r in rows),
                final_share=x["final"]["share"],final_wet=x["final"]["wet"],
                final_bulk_pl=x["final"]["free"]*run.donor.WATER_PL,
                min_clearance=min(r["clearance"] for r in rows),
                budget_error=x["budget_error"],film_ledger_error=x["film_ledger_error"],
                maximum_port_error=x["maximum_port_error"],native_rejections=x["native_rejections"],
                exterior_crossings=x["maximum_crossing"],crossings=crossings(x),
                persistent_events=x["persistent_events"],final_total_pl=x["final"]["water"]*run.donor.WATER_PL)


def main(complete):
    fixture=json.loads((HERE/"fixtures.json").read_text())
    assert fixture["ports"]["passive"] and len(fixture["states"])==4
    data=[]
    for step in run.STEPS+run.EXTRA:
        p=HERE/"shared-report-0.001/replay/branches"/f"{step:g}.json"
        if p.exists(): data.append(json.loads(p.read_text()))
    if complete: assert all(any(x["step"]==s for x in data) for s in run.STEPS)
    rows=[verify(x) for x in data]
    comparisons=[]
    for a,b in zip(data[:-1],data[1:]):
        one,two=observations(a),observations(b)
        times=sorted(one)
        assert set(times)<=set(two)
        aa,bb=physical_amounts(a),physical_amounts(b)
        names=set(aa)|set(bb)
        difference=np.asarray([abs(aa.get(k,np.zeros(2))-bb.get(k,np.zeros(2))) for k in names])
        comparisons.append(dict(coarse=a["step"],fine=b["step"],common_times=len(times),
            maximum_common_share_difference=max(abs(one[t]["share"]-two[t]["share"]) for t in times),
            final_share_difference=abs(a["final"]["share"]-b["final"]["share"]),
            maximum_final_amount_difference=difference.max(axis=0).tolist(),
            l1_final_amount_difference=difference.sum(axis=0).tolist(),
            same_dominant_identity=all(one[t]["label"]==two[t]["label"] for t in times)))
    reporting=[]
    reference=next((x for x in data if x["step"]==.000625),None)
    for cutoff in (.0005,.002):
        p=HERE/f"shared-report-{cutoff:g}/replay/branches/0.000625.json"
        if not p.exists() or reference is None: continue
        x=json.loads(p.read_text())
        verify(x)
        for key in ("fluid","pairs","budget_error","film_ledger_error","source_delta","guard_trace"):
            assert x[key]==reference[key],key
        for a,b in zip(x["micro"]+x["boundaries"],reference["micro"]+reference["boundaries"],strict=True):
            assert {k:v for k,v in a.items() if k!="wet"}=={k:v for k,v in b.items() if k!="wet"}
        count_changes=[abs(a["wet"]-b["wet"]) for a,b in zip(x["micro"]+x["boundaries"],
                            reference["micro"]+reference["boundaries"],strict=True)]
        assert max(count_changes)>0,"Reporting control should change some pocket counts"
        reporting.append(dict(cutoff=cutoff,physical_trajectory_identical=True,final_wet=x["final"]["wet"],
                              maximum_pocket_count_difference=max(count_changes)))
    if complete: assert len(reporting)==2
    quantitatively_qualified=False
    if len(comparisons)>=2:
        a,b=comparisons[-2:]
        quantitatively_qualified=(a["maximum_common_share_difference"]<.01 and b["maximum_common_share_difference"]<.01
            and np.all(np.asarray(b["maximum_final_amount_difference"])<=np.asarray(a["maximum_final_amount_difference"])))
    run.common.write(HERE/"summary.json",dict(fixtures=fixture,branches=rows,comparisons=comparisons,
            reporting=reporting,quantitatively_qualified=bool(quantitatively_qualified),
            maintenance_all_completed_clocks=all(r["qualified"] for r in rows),
            share_tolerance_last_two_pass=bool(len(comparisons)>=2 and all(
                c["maximum_common_share_difference"]<.01 for c in comparisons[-2:])),
            coupling_audit_scope="coarse step 0.005 only"))
    for x in rows: print(x["step"],x["qualified"],x["minimum_share"],x["final_share"],x["crossings"])
    for x in comparisons: print("refinement",x)
    print("reporting",reporting,"quantitative gate",quantitatively_qualified)


if __name__=="__main__":
    parser=ArgumentParser(); parser.add_argument("--complete",action="store_true")
    main(parser.parse_args().complete)
