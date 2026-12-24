"""Audit the saved neck replays, including separated time and spatial checks."""
import json

import numpy as np

from run import HERE, NOMINAL, LENGTH, geometry_and_state, earlier, compare_original


def relative(a, b, floor):
    return abs(a - b) / max(abs(b), floor)


def rate_changes(rows):
    return [
        {key: relative(a[key], b[key], 1e-6 if key == "slit_net" else 1e-12)
         for key in ("max_area", "slit_net") if a[key] is not None}
        for a, b in zip(rows[:-1], rows[1:])
    ]


def main():
    ref = earlier()
    geometry, _, _ = geometry_and_state(ref)
    volunit = geometry.hull_volume * ref.WATER_FRACTION
    cases = {}
    for folder in ("branches", "refined", "mechanism"):
        for file in sorted((HERE / folder).glob("*.json")):
            row = json.loads(file.read_text())
            key = (row["arm"], row["dt"], row["intervals"])
            assert key not in cases
            cases[key] = row
            points = row["checkpoints"]
            if row.get("censor"):
                assert row["arm"].endswith("_flow_block")
                assert points[-1]["t"] < row["censor"]["time"] <= points[-1]["t"] + .02 + 1e-10
            else:
                assert len(points) == 701
            np.testing.assert_allclose([s["t"] for s in points], 16 + np.arange(len(points)) * .02, atol=1e-12)
            if row["config"]["storage"]:
                residual = max(abs(s["area"] * LENGTH / volunit - s["neck_volume"]) for s in points)
                assert residual < 1e-11
            if row["arm"].endswith("_flow_block"):
                assert row["slit_net"] == row["slit_gross"] == 0.
    assert len(cases) == 41
    compare_original(cases["original", .02, 256])
    comparisons = {}
    for arm in NOMINAL:
        space = [cases[arm, .005, n] for n in (128, 256, 512)]
        clocks = ([cases[arm, dt, 256] for dt in (.02, .01, .005)] + [cases[arm, .0025, 512]]
                  if arm == "original" else [cases[arm, dt, 512] for dt in (.00125, .000625, .0003125)])
        t, x = rate_changes(clocks)[-2:], rate_changes(space)
        decisions = {(bool(r["first_open"] is not None), r["sustained"], r["crossing"]) for r in clocks + space}
        comparisons[arm] = dict(clock_changes=t, spatial_changes=x,
                                distinct_decisions=[list(d) for d in sorted(decisions)],
                                rate_gate=all(v <= .05 for rows in t + x for v in rows.values()))
    maxima = {}
    for key in ("lobe_balance_error", "ownership_error", "port_balance_error"):
        maxima[key] = max(r[key] for r in cases.values() if r[key] is not None)
    maxima["global_water"] = max(r["max_mass_error"][0] for r in cases.values())
    maxima["global_solute"] = max(r["max_mass_error"][1] for r in cases.values())
    archive = dict(cases=len(cases), archive_replay=True, decisions=comparisons, budget_maxima=maxima,
                   censored={"/".join(map(str, key)): r["censor"] for key, r in cases.items() if r.get("censor")},
                   sustained=[list(key) for key, r in cases.items() if r["sustained"]],
                   crossing=[list(key) for key, r in cases.items() if r["crossing"]],
                   target_pooled_with_other_lobes=[list(key) for key, r in cases.items() if r["target_shared_steps"]])
    (HERE / "verification.json").write_text(json.dumps(archive, indent=2, allow_nan=False) + "\n")
    print(json.dumps(archive, indent=2))


if __name__ == "__main__":
    main()
