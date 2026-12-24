"""Audit the all-edge runs and compare retention and geometry across clocks."""
import json

import numpy as np

from run import HERE, PRE, SEEDS


def key(e):
    return tuple(tuple(p) for p in e["pockets"])


def record(a,baseline):
    f,ref = a["snapshots"][-1],baseline["snapshots"][-1]
    labs = dict(zip(f["addresses"],f["labels"]))
    other = dict(zip(ref["addresses"],ref["labels"]))
    inside = dict(zip(f["addresses"],f["inner"]))
    other_inside = dict(zip(ref["addresses"],ref["inner"]))
    common = {k for k in labs if inside[k] and other_inside[k]}
    retained = sum(q["continued"] for q in a["families"])
    wet_span = max(s["wet"] for s in a["snapshots"])
    row = dict(seed=a["seed"],clock=a["dt"],qualified_cavity=a["persistent_cavity"],
               tail_dominance=a["fluid_dominance_tail"],neck_failures=a["neck_failures"],
               local_paths=a["measurable_edges"],episodes=a["measurable_episodes"],
               max_dwell=a["longest"],peak_apertures=a["peak_connected_slits"],eligible=a["eligible_edge_count"],
               attached_to_candidate=len(a["links_into_dominant_candidate"]),
               local_transfer=a["qualified_slit_transfer"],all_transfer=a["all_slit_transfer"],
               peak_wet=wet_span,final_wet=f["wet"],final_compartments=f["pools"],final_lead_lobes=a["final_lead_contains_pockets"],
               final_water=f["water"],final_share=f["share"],
               max_tail_share=a["tail_max_share"],min_tail_share=a["tail_min_share"],
               crossing=a["max_crossing"],outer_axis=f["env_axis"],volume_change_vs_fixed=f["water"]-ref["water"],
               share_change_vs_fixed=f["share"]-ref["share"],label_matches=sum(labs[key]==other[key] for key in labs),
               common_inner=len(common),label_matches_common_inner=sum(labs[key]==other[key] for key in common),
               inner_profiles=f["inner_counts"],daughter_n=len(a["families"]),daughter_retained=retained,
               water_error=a["water_salt_error"][0],osmolyte_error=a["water_salt_error"][1],
               ligand_error=a["max_ligand_error"],balance_error=a["storage_error"])
    assert f["n"]==64 and f["t"]==36. and a["tail_samples"]>=1000
    assert max(row[k] for k in ("water_error","osmolyte_error","ligand_error","balance_error"))<1e-8
    if row["qualified_cavity"]:
        assert row["min_tail_share"]>=.8 and not row["neck_failures"] and not row["crossing"]
    return row


def main():
    table = []
    paired = []
    for seed in SEEDS:
        branches = []
        for h in (.5,.25):
            path = HERE/"branches"/f"{seed}-all-{h:g}.json"
            a = json.loads(path.read_text())
            fixed = json.loads((PRE/"branches"/f"{seed}-fixed-{h:g}.json").read_text())
            y = record(a,fixed)
            table.append(y)
            branches.append(a)
            print(seed,h,y["local_paths"],y["max_dwell"],y["qualified_cavity"],y["final_share"],
                  len(y["neck_failures"]),flush=True)
        keys = [{key(e) for e in p["edge_episodes"] if e["measurable"]} for p in branches]
        paired.append(dict(seed=seed,same_paths=sorted(keys[0]&keys[1]),count_common=len(keys[0]&keys[1]),
                           reached_80_on_both=all(x["persistent_cavity"] for x in branches)))
    (HERE/"summary.json").write_text(json.dumps(dict(trajectories=table,clock_comparisons=paired),
                                                indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
