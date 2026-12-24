"""Verify restart matching and summarize actual linked pressure feedback."""
import json
import sys
from unittest.mock import patch

import numpy as np

from run import DRAIN, FACTORS, HERE, SEED, START, drain, load

with patch.dict(sys.modules, run=drain.wet_bridge):
    wet_audit = load("pressure_wet_audit",drain.WET/"audit.py")


def read(step,factor,mode):
    return json.loads((HERE/"branches"/f"{step:g}-{factor:g}-{mode}.json").read_text())


def audit_row(r,ref):
    z=wet_audit.summary(r)
    for key in ("curvature_factor","all_pairs","last_connected","pressure_audit"):
        z[key]=r[key]
    assert [s for s in r["snapshots"] if s["t"]<=START]==[s for s in ref["snapshots"] if s["t"]<=START]
    p0=next(s for s in ref["pressure_trace"] if s["t"]==START)
    p1=next(s for s in r["pressure_trace"] if s["t"]==START)
    for a,b in zip(p0["wet"],p1["wet"],strict=True):
        assert a["contact"]==b["contact"]
        np.testing.assert_allclose([a["free"],a["pressure"]],[b["free"],b["pressure"]],rtol=0.,atol=2e-15)
    for k in ("virtual_gross","exchange_trace","exchange_tail","snapshots","edge_episodes"):
        if not r["all_pairs"] and r["curvature_factor"]==1.:
            baseline=json.loads((DRAIN/"branches"/f'{SEED}-{r["nominal_dt"]:g}-retained-on.json').read_text())
            assert r[k]==baseline[k],k
    z["final_group_size"]=r["exchange_tail"][-1]["group_size"]
    z["peak_all_connected_share_after_t18"]=max(s["connected_share"] for s in r["exchange_trace"] if s["t"]>=START)
    z["sampled_positive_slope_pairs"]=0
    z["sampled_linked_pairs"]=0
    z["last_linked_sample"]=None
    for item in r["pressure_trace"]:
        if item["t"]<START or not item["paths"]:
            continue
        z["last_linked_sample"]=item
        by_id={tuple(x["contact"]):x for x in item["wet"]}
        for path in item["paths"]:
            a,b=[by_id[tuple(k)] for k in path["pockets"]]
            z["sampled_linked_pairs"]+=1
            z["sampled_positive_slope_pairs"]+=all(v["slope"]>0. and v["pressure"]>0. for v in (a,b))
    return z


def main():
    all_rows=[]
    for step in (.5,.25):
        ref=read(step,1.,"local")
        modes=["local"]
        if (HERE/"branches"/f"{step:g}-4-all.json").exists():
            modes.append("all")
        for mode in modes:
            for f in (FACTORS if mode=="local" else (1.,4.)):
                out=audit_row(read(step,f,mode),ref)
                all_rows.append(out)
                print(step,mode,f,*(out[k] for k in (
                    "last_connected","final_group_size","final_wet","final_water","final_individual_share",
                    "tail_min_individual","tail_min_connected","max_crossing","sustained_individual_dominance",
                    "sustained_exchange_dominance","persistent_cavity")))
                print("   ",out["pressure_audit"],out["sampled_positive_slope_pairs"],out["sampled_linked_pairs"])
    live=[f for f in FACTORS if all(z["sustained_individual_dominance"] for z in all_rows
                                   if not z["all_pairs"] and z["curvature_factor"]==f)]
    needs_all_pairs=not live and any(not z["all_pairs"] and z["final_group_size"]==1 and z["final_wet"]>1 for z in all_rows)
    (HERE/"summary.json").write_text(json.dumps(dict(replays=all_rows, live_candidates=live,
                     diagnostic_trigger=needs_all_pairs),indent=2,allow_nan=False)+"\n")
    print("Live candidates",live,"Loss of local paths gate",needs_all_pairs)


if __name__=="__main__":
    main()
