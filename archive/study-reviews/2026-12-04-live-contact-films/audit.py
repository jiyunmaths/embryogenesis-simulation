"""Audit conservation, matched starts and sustained enclosed bulk dominance."""
import hashlib
import json

import numpy as np

from run import ARCHIVE, GAPS, HERE, START, live, load

CONTROL=ARCHIVE/"2026-12-04-live-curvature-cavity"/"branches"
CHECKS=load("wet_edge_checks",live.early.HERE/"verify.py")
PINS={
    .5:"baa045c8c0fa19e555c1a325dc4e04b079f60273ec4b9a77c71681ab968c8090",
    .25:"10e5e91fc4a4391c928481330486fc401aa59292235cfa5c63aa8cf759eed553",
}


def read(path):
    return json.loads(path.read_text())


def verify(r,control):
    step=r["dt"]
    sub=step*.01
    assert r["config"]==control["config"] and r["config"]["pumping"]
    inter=lambda row:[s for s in row["snapshots"] if s["t"]<=START]
    assert inter(r)==inter(control)
    assert r["division"]==control["division"]
    assert r["tail_samples"]==round(5./sub)+1
    assert max(r["water_salt_error"])<1e-8 and r["max_ligand_error"]<1e-7 and r["storage_error"]<1e-9
    kept=[r[k] for k in ("peak_connected_slits","time_with_multiple_apertures",
                         "maximum_connected_pockets","time_with_three_connected")]
    np.testing.assert_allclose(CHECKS.reconstruct(r["edge_episodes"],sub),kept,rtol=0.,atol=1e-9)
    assert CHECKS.reconstruct(r["expanded_edge_episodes"],sub)[0]==r["expanded_peak_slits"]
    assert r["film_trace"][0]["t"]==START and r["film_trace"][0]["film_volume"]==0.
    assert r["film_trace"][0]["completed"]==0 and r["film_trace"][0]["film_flow"]==0.
    assert r["film_dry_time"]+1e-10>=r["film_longest_dry"]
    assert 0.<=r["film_dry_gross"]<=r["film_gross"]+1e-10
    assert abs(sum(v for _,v in r["signed_film_transfer"]))<1e-10
    if r["film_dry_gross"]>1e-8:
        assert r["film_hops"]>=2 and r["film_dry_time"]>0.
    tail=r["individual_tail"]
    tail=tail+[dict(t=36.,share=r["final_film_free_share"],label=r["final_film_winner"],clearance=r["final_film_winner_clear"])]
    np.testing.assert_allclose([s["t"] for s in tail],np.linspace(31.,36.,round(5./sub)+1),rtol=0.,atol=1e-12)
    assert all(0.<=s["share"]<=1.+1e-12 for s in tail)
    min_share=min(s["share"] for s in tail)
    winner=tail[-1]["label"]
    sustained=(min_share>=.8 and winner is not None and all(s["label"]==winner for s in tail))
    enclosing=(all(s["clearance"] is not None and s["clearance"]>=.01 for s in tail)
               and not r["max_crossing"] and not r["neck_failures"])
    fed=sustained and enclosing and r["net_film_to_winner"]>=1e-5
    final=r["snapshots"][-1]
    np.testing.assert_allclose(final["water"],r["final_total_free_water"]+r["film_volume_final"]+r["final_bulk_neck_water"],
                               rtol=0.,atol=1e-10)
    an=control["snapshots"][-1]
    assert final["addresses"]==an["addresses"] and final["t"]==36. and final["n"]==64
    changes=[i for i,x,y in zip(final["addresses"],final["labels"],an["labels"],strict=True) if x!=y]
    summary={k:r[k] for k in ("dt","clock","film_gap","first_film","film_volume_peak","film_volume_final","film_geometry_return",
                  "film_count_peak","film_hops","film_gross","film_dry_gross","film_dry_time","film_longest_dry",
                  "final_film_free_share","final_film_winner","final_film_winner_clear","net_film_to_winner",
                  "measurable_edges","longest","peak_connected_slits","expanded_peak_slits",
                  "maximum_physical_hops","persistent_cavity","neck_failures","max_crossing","storage_error",
                  "water_salt_error","max_ligand_error","elapsed")}
    return dict(summary,final_water=final["water"],final_total_free_water=r["final_total_free_water"],
                final_free_water_below_cutoff=r["final_free_water_below_cutoff"],final_bulk_neck_water=r["final_bulk_neck_water"],
                final_film_share=r["film_volume_final"]/max(final["water"],1e-30),control_water=an["water"],final_bulk_pockets=final["wet"],
                final_bulk_groups=final["pools"],control_final_share=an["share"],control_final_pockets=an["wet"],
                minimum_bulk_share_in_tail=min_share,maximum_bulk_share_in_tail=max(s["share"] for s in tail),
                minimum_winner_clearance=min((s["clearance"] for s in tail if s["clearance"] is not None),default=None),
                sustained_individual_dominance=sustained,sustained_enclosure=enclosing,film_fed_cavity=fed,
                marker_changes=changes,tracked_families_agree=r["families"]==control["families"])


def main():
    rows=[]
    for step in (.5,.25):
        control=CONTROL/f"1314-{step:g}-4.json"
        assert hashlib.sha256(control.read_bytes()).hexdigest()==PINS[step]
        reference=read(control)
        for gap in GAPS:
            r=read(HERE/"branches"/f"1314-{step:g}-{gap:g}.json")
            z=verify(r,reference)
            previous=HERE/"superseded-counter"/"branches"/f"1314-{step:g}-{gap:g}.json"
            if previous.exists():
                before=read(previous)
                for key in ("snapshots","individual_tail","film_volume_final","film_dry_gross","signed_film_transfer"):
                    assert before[key]==r[key],key
                z["matched_before_counter_fix"]=True
            rows.append(z)
            print(step,gap,*(z[k] for k in ("first_film","film_count_peak","film_hops","film_gross","film_dry_gross",
                        "final_bulk_pockets","final_film_free_share","minimum_bulk_share_in_tail",
                        "max_crossing","film_fed_cavity","persistent_cavity")))
    paired=[]
    for gap in GAPS:
        arms=[z for z in rows if z["film_gap"]==gap]
        if all(z["film_fed_cavity"] for z in arms):
            paired.append(dict(gap=gap,winner_agreement=arms[0]["final_film_winner"]==arms[1]["final_film_winner"]))
    (HERE/"summary.json").write_text(json.dumps(dict(live=rows,passing_gap=paired),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
