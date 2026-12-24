"""Audit common-state hydraulic replays and compare clocks at shared times."""
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("common_hydraulic_replay",HERE/"run.py")
run=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=run
spec.loader.exec_module(run)


def common_rows(x):
    # The post-geometry observation takes precedence at an update boundary.
    return {round(r["t"],9):r for r in x["micro"]+x["boundaries"]}


def verify(x,inputs):
    assert x["checkpoint_sha256"]==inputs["checkpoint_sha256"]
    assert x["start"]==43. and x["end"]==48. and x["aperture_intervals"]==256
    assert len(x["micro"])==round(5./x["step"])
    np.testing.assert_allclose([r["t"] for r in x["micro"]],
                              43.+np.arange(len(x["micro"]))*x["step"],rtol=0.,atol=1e-10)
    np.testing.assert_allclose([r["t"] for r in x["boundaries"]],np.arange(43.5,48.1,.5),rtol=0.,atol=1e-10)
    assert max(abs(v) for v in x["budget_error"])<1e-10
    assert abs(x["film_ledger_error"])<1e-10
    assert x["inventory_error"]<1e-9 and max(x["exchange_error"])<1e-12
    assert x["compartment_remap_error"]<1e-12 and x["projection_error"]<1e-10
    rows=x["micro"]+x["boundaries"]
    target=x["micro"][0]["label"]
    assert len(x["persistent_events"])==1
    conversion=x["persistent_events"][0]
    assert conversion["t"]==43.5 and conversion["compartment"]==target
    assert conversion["recipients"]==1
    assert all(r["independent"] and r["physical_label"]==target
               for r in rows if r["t"]>=conversion["t"])
    gate=(x["maximum_crossing"]==0 and x["native_rejections"]==0 and all(
        r["label"]==target and r["share"]>=.8 and r["clearance"]>=run.donor.base.MARGIN for r in rows))
    assert bool(gate)==x["qualified"]
    assert x["minimum_share"]==min(r["share"] for r in rows)
    return dict(step=x["step"],qualified=x["qualified"],minimum_share=x["minimum_share"],
                final_share=x["final"]["share"],final_wet=x["final"]["wet"],
                final_bulk_pl=x["final"]["free"]*run.donor.WATER_PL,
                minimum_clearance=x["minimum_clearance"],budget_error=x["budget_error"],
                film_ledger_error=x["film_ledger_error"],native_rejections=x["native_rejections"],
                exterior_crossings=x["maximum_crossing"],persistent_events=x["persistent_events"],
                external_pl=x["external_pl"],final_stored_pl=x["final_stored_pl"],
                lowest_share_time=min(rows,key=lambda r:r["share"])["t"],
                lowest_share_bulk_pl=min(rows,key=lambda r:r["share"])["free"]*run.donor.WATER_PL,
                lowest_share_total_pl=min(rows,key=lambda r:r["share"])["water"]*run.donor.WATER_PL)


def main():
    inputs=json.loads((HERE/"inputs.json").read_text())
    assert run.digest(HERE/"common_state.pkl")==inputs["checkpoint_sha256"]
    results=[json.loads((HERE/"replay/branches"/f"{step:g}.json").read_text()) for step in run.STEPS+run.EXTRA]
    assert results[0]["reference_reproduced"]
    assert all(x["input_graph_hashes"]==results[0]["input_graph_hashes"] for x in results)
    rows=[verify(x,inputs) for x in results]
    comparison=[]
    for coarse,fine in zip(results[:-1],results[1:]):
        a,b=common_rows(coarse),common_rows(fine)
        times=sorted(a)
        assert set(times)<=set(b)
        assert coarse["pairs"]==fine["pairs"]
        comparison.append(dict(coarse=coarse["step"],fine=fine["step"],common_times=len(times),
            max_common_share_difference=max(abs(a[t]["share"]-b[t]["share"]) for t in times),
            final_share_difference=abs(coarse["final"]["share"]-fine["final"]["share"]),
            max_final_amount_difference=np.max(abs(np.asarray(coarse["fluid"])-fine["fluid"]),axis=0).tolist(),
            same_dominant_identity=all(a[t]["label"]==b[t]["label"] for t in times)))
    run.write(HERE/"summary.json",dict(inputs=inputs,branches=rows,successive_comparisons=comparison))
    for row in rows:
        print(row["step"],row["qualified"],row["minimum_share"],row["final_share"],row["final_wet"])
    print(json.dumps(comparison,indent=2))


if __name__=="__main__": main()
