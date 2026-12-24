"""Recompute scored geometry and check sampled 3D components on two voxel grids."""

import csv
import json

import numpy as np
from scipy import ndimage

from run import ARMS, CAP_HEIGHT, CAP_VOLUME, CLOCKS, HERE, SEEDS, WATER_FRACTION


def voxel_union(centers, normals, radii, h):
    span = radii[:, None]
    start = (np.floor(np.min(centers - span, axis=0) / h) - 2) * h
    stop = (np.ceil(np.max(centers + span, axis=0) / h) + 2) * h
    shape = np.rint((stop - start) / h).astype(int)
    voxels = np.zeros(shape, dtype=bool)
    for x, n, r in zip(centers, normals, radii):
        lo = np.maximum(0, np.floor((x - r - start) / h).astype(int))
        hi = np.minimum(shape, 1 + np.ceil((x + r - start) / h).astype(int))
        ix = tuple(slice(a, b) for a, b in zip(lo, hi))
        axes = np.ogrid[ix]
        offset = [start[j] + (axes[j] + 0.5) * h - x[j] for j in range(3)]
        normal = abs(sum(u * w for u, w in zip(n, offset)))
        radial = np.maximum(0, sum(x*x for x in offset) - normal**2)
        sphere = r * (1 + CAP_HEIGHT**2) / (2 * CAP_HEIGHT)
        z0 = sphere - r * CAP_HEIGHT
        voxels[ix] |= (normal + z0)**2 + radial <= sphere**2
    labels, _ = ndimage.label(voxels)
    sizes = np.bincount(labels[voxels])
    filled = int(voxels.sum())
    if filled == 0:
        return dict(h=h, volume=0., components=0, largest_share=0.)
    return dict(h=h, volume=float(h**3 * filled), components=int(len(sizes) - 1),
                largest_share=float(sizes.max() / filled))


def geometry_check(z, rec, v):
    ix = rec["final"]["lead_members"]
    if not ix:
        return None
    radii = np.cbrt(v[ix] * WATER_FRACTION * float(z["hull_volume"]) / CAP_VOLUME)
    tests = [voxel_union(z["x"][ix], z["normal"][ix], radii, h) for h in (0.0125, 0.00625)]
    analytic_volume = CAP_VOLUME * np.sum(radii**3)
    return dict(volume_sum=float(analytic_volume),
                voxel_relative_to_sum=[test["volume"] / analytic_volume for test in tests], voxels=tests)


def row(seed, arm, dt, rec, volume):
    f = rec["final"]
    events = rec["events"]
    eligible = [e for e in events if e["minimum_clearance"] >= 0.01]
    return dict(seed=seed, arm=arm, dt=dt, first_open=rec["first_open"], first_wet=rec["first_wet"],
                first_join=events[0]["t"] if events else None,
                first_enclosed_pair_join=eligible[0]["t"] if eligible else None,
                joins=len(events), enclosed_pair_joins=len(eligible),
                max_wet=max(s["open_water"] for s in rec["snapshots"]),
                final_wet=f["open_water"], final_groups=f["groups"], final_share=f["share"],
                final_water_percent=f["water"], peak_water_percent=max(s["water"] for s in rec["snapshots"]),
                final_lead_clearance=f["clearance"], final_lead_lobes=len(f["lead_members"]),
                max_crossings=max(s.get("crossing", 0) for s in rec["snapshots"]),
                final_exposed_water_percent=f["exposed_water"], remap_water_loss_percent=f["lost"][0],
                water_balance_error=rec["budget_error"][0], solute_balance_error=rec["budget_error"][1],
                qualified=rec["coupled_dominance"])


def main():
    rows = []
    pairs = []
    audits = {}
    for seed in SEEDS:
        raw = json.loads((HERE / f"history_{seed}.json").read_text())
        assert raw["validation"]["max_ref_vol_err"] < 1e-8
        with np.load(HERE / f"geometry_{seed}.npz") as z:
            for arm in ARMS:
                two = []
                for dt in CLOCKS:
                    rec = raw["records"][f"{arm}:{dt:g}"]
                    volume = z[f"{arm}_{dt:g}"]
                    np.testing.assert_allclose(rec["final"]["water"], volume.sum(), atol=1e-10)
                    val = row(seed, arm, dt, rec, volume)
                    two.append(val)
                    if dt == min(CLOCKS):
                        audits[f"{seed}/{arm}"] = geometry_check(z, rec, volume)
                a, b = two
                pairs.append(dict(seed=seed, arm=arm, agreement=all(a[k] == b[k] for k in
                                  ("qualified", "final_wet", "final_groups", "final_lead_lobes", "max_crossings")),
                                  join_agreement=(a["joins"] > 0) == (b["joins"] > 0),
                                  enclosed_join_agreement=(a["enclosed_pair_joins"] > 0) == (b["enclosed_pair_joins"] > 0),
                                  share_error=abs(b["final_share"] - a["final_share"]),
                                  water_percent_error=abs(b["final_water_percent"] - a["final_water_percent"])))
                rows.extend(two)
    with (HERE / "scores.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (HERE / "verification.json").write_text(json.dumps(dict(pairs=pairs, endpoint_voxels=audits),
                                                         indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
