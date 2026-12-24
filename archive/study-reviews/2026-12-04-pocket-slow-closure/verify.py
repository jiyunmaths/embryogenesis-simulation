"""Audit episode connectivity and apply the registered live-run gate."""
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"2026-12-04-early-pocket-necks"))
from verify import reconstruct


def connected_duration(row):
    step = row["hydraulic_dt"]
    bins = round(36./step)
    edges = [[] for _ in range(bins)]
    for e in row["edge_episodes"]:
        for tick in range(round(e["start"]/step), round(e["end"]/step)):
            edges[tick].append(set(map(tuple, e["pockets"])))
    streak = longest = 0
    for pairs in edges:
        linked = any(a & b for i, a in enumerate(pairs) for b in pairs[i+1:])
        streak = streak+1 if linked else 0
        longest = max(streak, longest)
    return longest*step


def audit(row):
    dt = row["hydraulic_dt"]
    checks = (row["peak_connected_slits"], row["time_with_multiple_apertures"],
              row["maximum_connected_pockets"], row["time_with_three_connected"])
    np.testing.assert_allclose(checks, reconstruct(row["edge_episodes"], dt), rtol=0., atol=1e-9)
    np.testing.assert_allclose(row["longest_three_connected"], connected_duration(row), rtol=0., atol=1e-9)
    assert row["tail_samples"] == round(5/dt)+1
    assert row["snapshots"][-1]["t"] == 36.
    assert max(row["max_water_salt_error"]) < 1e-8 and row["storage_error"] < 1e-9
    out = {k:row[k] for k in ("history", "nominal_dt", "hydraulic_dt", "close_time",
                             "first_wet_pair", "first_aperture", "longest_three_connected", "largest_available_wet_group",
                             "time_available_three", "time_with_three_connected", "peak_connected_slits",
                             "maximum_connected_pockets", "time_with_multiple_apertures", "peak_joined_share",
                             "measurable_edges", "longest", "qualified_slit_transfer", "episode_end_reasons", "max_crossing",
                             "neck_failures", "persistent_cavity", "max_water_salt_error", "storage_error",
                             "tail_min_share", "tail_max_share")}
    final = row["snapshots"][-1]
    out.update(final_share=final["share"], final_pools=final["pools"], final_water=final["water"])
    return out


def main():
    rows = []
    selected = []
    for seed in (1314, 1315):
        passed = []
        for tau in (.25, 1., 4., 16.):
            active = []
            for step in (.5, .25):
                path = HERE/"branches"/f"{seed}-{step:g}-{tau:g}.json"
                out = audit(json.loads(path.read_text()))
                active.append(out)
                rows.append(out)
                print(seed, tau, step, out["first_aperture"], out["peak_connected_slits"],
                      out["maximum_connected_pockets"], out["largest_available_wet_group"],
                      round(out["longest"], 5), round(out["qualified_slit_transfer"], 6),
                      round(out["final_share"], 6), out["episode_end_reasons"])
            if tau>.25 and all(z["longest_three_connected"]>=.25-1e-9 and not z["neck_failures"]
                               and not z["max_crossing"] for z in active):
                passed.append(tau)
        if passed:
            selected.append(dict(history=seed, close_time=min(passed)))
    (HERE/"summary.json").write_text(json.dumps(dict(replays=rows, live_candidates=selected), indent=2)+"\n")
    print("Live candidates", selected)


if __name__=="__main__":
    main()
