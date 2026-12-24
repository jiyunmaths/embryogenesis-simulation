"""Verify paired baselines and independently reconstruct physical edge overlap."""
import hashlib
import json

import numpy as np

from run import HERE, early, load, pressure

CONTROL=early.HERE
PINS={
    .5:"fe0989ef739cee1b062d585b0a3d86cc31ff6d69411acf4b106adb73e07a5795",
    .25:"debc7a4a5b48a295eb7ab03f8933a313c71089b6a3fa46c41f61c1fd0827671c",
}
prior_checks=load("early_opening_verification",CONTROL/"verify.py")


def read(path):
    return json.loads(path.read_text())


def check(r,old):
    step=r["dt"]
    small=step*.01
    assert r["config"]==old["config"] and r["config"]["pumping"]==1.
    assert r["division"]==old["division"]
    old_prefix=[s for s in old["snapshots"] if s["t"]<=pressure.START]
    prefix=[s for s in r["snapshots"] if s["t"]<=pressure.START]
    assert prefix==old_prefix and prefix[-1]["t"]==pressure.START
    x,y=r["snapshots"][-1],old["snapshots"][-1]
    assert x["t"]==y["t"]==36. and x["n"]==y["n"]==64
    assert x["addresses"]==y["addresses"]
    assert len(r["anchors_at_switch"])>0
    assert r["tail_samples"]==round(5./small)+1
    assert r["storage_error"]<1e-9
    assert max(r["water_salt_error"])<1e-8
    assert r["max_ligand_error"]<1e-7
    primary=prior_checks.reconstruct(r["edge_episodes"],small)
    np.testing.assert_allclose(primary,[
        r["peak_connected_slits"],r["time_with_multiple_apertures"],
        r["maximum_connected_pockets"],r["time_with_three_connected"]],rtol=0.,atol=1e-9)
    assert min((e["start"] for e in r["edge_episodes"]),default=None)==r["first_aperture"]
    np.testing.assert_allclose(sum(e["gross"] for e in r["edge_episodes"]),r["qualified_slit_transfer"],
                               rtol=0.,atol=1e-12)
    main={k:r[k] for k in ("dt","clock","persistent_cavity","fluid_dominance_tail","tail_min_share","tail_max_share",
                           "peak_connected_slits","maximum_connected_pockets","time_with_multiple_apertures",
                           "time_with_three_connected","measurable_edges","measurable_episodes","longest",
                           "qualified_slit_transfer","first_wet_pair","neck_failures","storage_error",
                           "max_ligand_error","elapsed","remap_loss")}
    main.update(final_share=x["share"],final_pools=x["pools"],final_water=x["water"],final_wet=x["wet"],
                final_clearance=x["lead_clearance"],boundary_crossing=r["max_crossing"],
                final_tissue_axis=x["env_axis"])
    ext=prior_checks.reconstruct(r["expanded_edge_episodes"],small)
    assert ext[0]==r["expanded_peak_slits"] and ext[2]==r["expanded_maximum_sites"]
    assert r["maximum_physical_hops"]<=ext[2]-1
    assert r["expanded_maximum_wet_pockets"]<=ext[2]
    assert r["relay_time"]<=r["below_wet_edge_time"]+1e-10
    if r["maximum_physical_hops"]<4:
        assert not r["four_hop_time"]
    ids=[tuple(s["label"] or []) for s in r["individual_tail"]]
    final_fraction=r["constitutive_snapshots"][-1]["largest_individual"]
    final_lead=list(map(tuple,x["lead"]))
    assert r["constitutive_snapshots"][-1]["t"]==36.
    min_fraction=min(final_fraction,min(s["share"] for s in r["individual_tail"]))
    assert min_fraction<=r["tail_min_share"]+1e-12
    single_pass=(min_fraction>=.8 and all(a==ids[0] for a in ids) and final_lead==[ids[0]]
                 and all(s["clearance"] is not None and s["clearance"]>=.01 for s in r["individual_tail"])
                 and x["lead_clearance"]>=.01 and not r["max_crossing"] and not r["neck_failures"])
    width=ext[0]
    changed=[k for k,u,v in zip(x["addresses"],x["labels"],y["labels"],strict=True) if u!=v]
    return dict(main,expanded_peak_slits=width,expanded_maximum_sites=ext[2],
                expanded_maximum_wet_pockets=r["expanded_maximum_wet_pockets"],
                expanded_time_multiple=ext[1],maximum_shared_edge_hops=r["maximum_physical_hops"],
                four_hop_time=r["four_hop_time"],below_wet_edge_time=r["below_wet_edge_time"],
                relay_time=r["relay_time"],relay_flow=r["relay_flow"],
                first_physical_open=r["first_aperture"],peak_gap_to_length=r["peak_gap_to_length"],
                peak_storage=r["peak_storage"],max_water_salt_error=r["water_salt_error"],
                final_individual_share=final_fraction,tail_min_individual=min_fraction,
                single_pocket_dominance=single_pass,old_final_share=y["share"],old_final_pools=y["pools"],
                old_first_aperture=old["first_aperture"],old_measurable_edges=old["measurable_edges"],
                final_axis=x["env_axis"],old_final_axis=y["env_axis"],old_final_water=y["water"],
                changed_labels=changed,tracked_families_agree=r["families"]==old["families"],
                envelope_vol_error=r["envelope_vol_error"])


def main():
    rows=[]
    for step in (.5,.25):
        src=CONTROL/"branches"/f"1314-first_wet-{step:g}.json"
        assert hashlib.sha256(src.read_bytes()).hexdigest()==PINS[step]
        r=read(HERE/"branches"/f"1314-{step:g}-4.json")
        row=check(r,read(src))
        rows.append(row)
        print(step,*(row[k] for k in (
            "expanded_peak_slits","expanded_maximum_wet_pockets","maximum_shared_edge_hops","first_physical_open",
            "final_share","tail_min_share","final_pools","boundary_crossing","persistent_cavity")))
    (HERE/"summary.json").write_text(json.dumps(dict(live=rows,robust_cavity=all(z["persistent_cavity"] for z in rows)),
                                               indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
