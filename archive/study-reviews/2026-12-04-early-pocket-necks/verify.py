"""Reconstruct simultaneous openings from edge episodes and compare matched clocks."""
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRE = HERE.parent/"2026-12-04-all-pocket-necks"
SEEDS = (1314, 1315)
TIMESTEPS = (.5, .25)
CASES = ("first_wet", "delayed")


def read(path):
    return json.loads(path.read_text())


def read_branch(seed, mode, dt):
    return read(HERE/"branches"/f"{seed}-{mode}-{dt:g}.json")


def reconstruct(episodes, step):
    starts = defaultdict(set)
    ends = defaultdict(set)
    for e in episodes:
        edge = tuple(map(tuple, e["pockets"]))
        start, end = (round(e[k]/step) for k in ("start", "end"))
        np.testing.assert_allclose([start*step, end*step], [e["start"], e["end"]], atol=1e-10, rtol=0.)
        assert end > start
        starts[start].add(edge)
        ends[end].add(edge)
    boundaries = sorted(starts.keys() | ends.keys())
    active = set()
    peak = 0
    largest_group = 1
    simultaneous = connected = 0
    for time, following in zip(boundaries, boundaries[1:]):
        active.difference_update(ends.get(time, ()))
        active.update(starts.get(time, ()))
        if len(active) >= 2:
            simultaneous += following-time
        peak = max(peak, len(active))
        groups = []
        for a, b in sorted(active):
            touching = [g for g in groups if a in g or b in g]
            groups = [g for g in groups if g not in touching]
            groups.append({a, b}.union(*touching))
        size = max(map(len, groups), default=1)
        largest_group = max(largest_group, size)
        if size >= 3:
            connected += following-time
    return peak, simultaneous*step, largest_group, connected*step


def metrics(r):
    dt = r["dt"]
    assert r["snapshots"][-1]["t"] == 36 and r["snapshots"][-1]["n"] == 64
    assert r["tail_samples"] == round(5/(dt*.01))+1
    assert max(r["water_salt_error"]) < 1e-8
    assert r["max_ligand_error"] < 1e-7
    assert r["storage_error"] < 1e-9
    assert r["first_wet_pair"] is not None
    episodes = r["edge_episodes"]
    expected = (r["peak_connected_slits"], r["time_with_multiple_apertures"],
                r["maximum_connected_pockets"], r["time_with_three_connected"])
    np.testing.assert_allclose(reconstruct(episodes, dt*.01), expected, rtol=0., atol=1e-9)
    assert r["first_aperture"] == min((e["start"] for e in episodes), default=None)
    measured = [e for e in episodes if e["duration"] >= .25-1e-9 and e["gross"] >= 1e-5]
    assert len({tuple(map(tuple, e["pockets"])) for e in measured}) == r["measurable_edges"]
    assert len(measured) == r["measurable_episodes"]
    np.testing.assert_allclose(sum(e["gross"] for e in episodes), r["qualified_slit_transfer"], rtol=0., atol=1e-12)
    final = r["snapshots"][-1]
    lead_min = min(s["share"] for s in r["snapshots"] if s["t"] >= 31.)
    assert r["tail_min_share"] <= lead_min+1e-10
    if r["persistent_cavity"]:
        assert r["tail_min_share"] >= .8 and r["links_into_dominant_candidate"]
        assert not r["max_crossing"] and not r["neck_failures"]
    return dict(history=r["seed"], dt=dt, case=r["case"], clock=r["clock"],
                first_wet=r["first_wet"], first_wet_pair=r["first_wet_pair"],
                first_aperture=r["first_aperture"], early_peak=r["early_aperture_peak"],
                early_transfer=r["early_transfer"], early_wet_neighbor_time=r["early_wet_neighbor_time"],
                early_open_time=r["early_open_time"], peak_simultaneous=expected[0],
                concurrent_time=expected[1], peak_connected_pockets=expected[2], connected_time=expected[3],
                peak_joined_share=r["peak_share_among_merged_pockets"],
                measurable_edges=r["measurable_edges"], measurable_episodes=r["measurable_episodes"],
                qualified_transfer=r["qualified_slit_transfer"], longest_episode=r["longest"],
                final_share=final["share"], final_water=final["water"], final_wet=final["wet"],
                final_pools=final["pools"], final_lead_pockets=r["final_lead_contains_pockets"],
                tail_min_share=r["tail_min_share"], tail_max_share=r["tail_max_share"],
                boundary_crossing=r["max_crossing"], neck_failures=r["neck_failures"],
                persistent_cavity=r["persistent_cavity"], env_axis_final=final["env_axis"],
                env_axis_peak=max(s["env_axis"] for s in r["snapshots"]),
                inner_counts=final["inner_counts"], eligible_families=len(r["families"]),
                continued_families=sum(f["continued"] for f in r["families"]),
                storage_error=r["storage_error"], water_salt_error=r["water_salt_error"],
                max_ligand_error=r["max_ligand_error"], elapsed=r["elapsed"])


def compare(a, b):
    assert a["division"] == b["division"]
    assert a["first_wet_pair"] == b["first_wet_pair"]
    assert not b["early_aperture_peak"] and not b["early_transfer"]
    prefix = 0
    for x, y in zip(a["snapshots"], b["snapshots"], strict=True):
        assert x["t"] == y["t"] and x["addresses"] == y["addresses"]
        if x["t"] <= a["first_wet_pair"]:
            assert x["labels"] == y["labels"]
            for k in ("state", "water", "env_axis", "cell_axis", "contact_conductance"):
                np.testing.assert_allclose(x[k], y[k], rtol=0., atol=2e-12)
            prefix += 1
    x, y = a["snapshots"][-1], b["snapshots"][-1]
    changed = [addr for addr, u, v in zip(x["addresses"], x["labels"], y["labels"], strict=True) if u != v]
    return dict(history=a["seed"], dt=a["dt"], matched_prefix_samples=prefix,
                changed_labels=changed, same_families=a["families"]==b["families"],
                change_in_final_axis=x["env_axis"]-y["env_axis"])


def main():
    trajectories = []
    pairs = []
    for seed in SEEDS:
        for dt in TIMESTEPS:
            early, late = [read_branch(seed, case, dt) for case in CASES]
            prior = read(PRE/"branches"/f"{seed}-all-{dt:g}.json")
            pairs.append(dict(compare(early, late), old_largest_share=prior["snapshots"][-1]["share"],
                              old_measurable_edges=prior["measurable_edges"]))
            trajectories.extend(metrics(r) for r in (early, late))
    out = dict(trajectories=trajectories, pairs=pairs)
    (HERE/"summary.json").write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")
    for r in trajectories:
        print(r["history"], r["dt"], r["case"], r["first_wet_pair"], r["first_aperture"],
              r["peak_simultaneous"], r["peak_connected_pockets"], r["measurable_edges"],
              *(round(r[k], 6) for k in ("longest_episode", "final_share", "tail_min_share", "tail_max_share")),
              r["final_pools"], r["boundary_crossing"], len(r["neck_failures"]), r["persistent_cavity"])


if __name__ == "__main__":
    main()
