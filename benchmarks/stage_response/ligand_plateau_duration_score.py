"""Recount same-cell retention in all matched post-withdrawal windows."""
import csv

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from benchmarks.stage_response import ligand_plateau_duration as T
from benchmarks.stage_response import four_change_recovery_ligand_score as F

P, W, S = F.P, T.W, T.S
FLAGS = ("mixed_at_release", "immediate", "next_day", "ever", "ever_release_tags",
         "final_day", "continuous", "nanog_first_day", "gata6_first_day")


def count(classes):
    in_band = np.stack([classes == i for i in (0, 1)], axis=-1)
    members = sliding_window_view(in_band, 25, axis=0).all(axis=-1)
    windows = (members.sum(axis=2) >= 2).all(axis=-1)
    anchored = ((members & in_band[0]).sum(axis=2) >= 2).all(axis=-1)
    # Recount both kinds by tracking each cell's consecutive readings in its band.
    streak = np.zeros(in_band.shape[1:], int)
    for t, current in enumerate(in_band):
        streak = (streak + 1) * current
        if t >= 24:
            long_enough = streak >= 25
            np.testing.assert_array_equal((long_enough.sum(axis=1) >= 2).all(axis=-1), windows[t-24])
            np.testing.assert_array_equal(((long_enough & in_band[0]).sum(axis=1) >= 2).all(axis=-1),
                                          anchored[t-24])
    ever = windows.any(axis=0)
    first = np.where(ever, windows.argmax(axis=0), -1)
    flags = dict(mixed_at_release=(in_band[0].sum(axis=1)>=2).all(axis=-1), immediate=windows[0],
                 next_day=windows[1], ever=ever, ever_release_tags=anchored.any(axis=0),
                 final_day=windows[-1], continuous=(in_band.all(axis=0).sum(axis=1)>=2).all(axis=-1),
                 nanog_first_day=members[0,...,0].sum(axis=1)>=2,
                 gata6_first_day=members[0,...,1].sum(axis=1)>=2)
    assert (flags["immediate"] <= flags["ever_release_tags"]).all()
    return flags, first, members


def csv_write(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def shortest(by_duration, field):
    panel = np.stack([r[field] for r in by_duration])
    first = np.where(panel.any(axis=0), np.asarray(T.HOLDS)[panel.argmax(axis=0)], -1)
    loss = (panel[:-1] & ~panel[1:]).any(axis=0)
    return first, loss


def run():
    T.verify()
    runs = S.read(T.OUT / "runs.json")
    assert runs["pin"] == S.sha(T.PIN)
    for name, spec in runs["cases"].items():
        assert spec["sha256"] == S.sha(T.OUT / f"{name}.npz")
    counts, contrasts, checks, dose_results, history_rows, dose_rows = {}, {}, {}, {}, [], []
    records, ends = {}, {}
    for level in T.R.LEVELS:
        with np.load(T.OUT / f"held_{level}.npz") as f:
            held = f["states"]
            first_hour = int(f["hours"][0])
            arrival, high, baseline = (f[k] for k in ("arrival", "high", "baseline"))
        for hold in T.HOLDS:
            release = arrival + hold
            rel = release - first_hour + np.arange(T.FOLLOW + 1)[:,None]
            reference = held[rel, T.INDEX]
            with np.load(T.OUT / f"hold{hold}_{level}.npz") as f:
                obs = f["states"]
                for k,v in (("release",release),("histories",W.HISTORIES),("cells",W.CELLS),
                            ("relative_hours",np.arange(T.FOLLOW+1)),("ligand",baseline),
                            ("baseline",baseline),("high",high),("arrival",arrival)):
                    np.testing.assert_array_equal(f[k], v)
            np.testing.assert_array_equal(obs[0], reference[0])
            for arm, signal in (("withdrawn",obs),("held",reference)):
                key = (hold, arm, level)
                classes = P.classify(signal)
                flags, first, members = count(classes)
                records[key], ends[key] = flags, classes[-1]
                counts[f"{hold}_{arm}_{level}"] = {k:int(v.sum()) for k,v in flags.items()}
                for h, history in enumerate(W.HISTORIES):
                    row = dict(level=level,hold=hold,arm=arm,history=int(history),release=int(release[h]),
                               first_window_start=int(first[h]))
                    row.update({k:int(v[h]) for k,v in flags.items()})
                    for name, offset in (("day1",0),("first",first[h]),("last",T.FOLLOW-24)):
                        for band, label in enumerate(("NANOG","GATA6")):
                            ids = W.CELLS[members[offset,h,:,band]] if offset >= 0 else []
                            row[f"{name}_{label}_ids"] = " ".join(map(str,ids))
                    history_rows.append(row)
            a, b, zero = (records[(hold,"withdrawn",level)],records[(hold,"held",level)],
                          records[(0,"withdrawn",level)])
            contrasts[f"{hold}_{level}"] = {
                k:{field:F.paired(a[field],ref[field]) for field in ("immediate","ever","final_day")}
                for k,ref in (("minus_held",b),("minus_zero",zero))}
        for field in ("immediate","ever","ever_release_tags","final_day"):
            first, loss = shortest([records[(d,"withdrawn",level)] for d in T.HOLDS],field)
            dose_results[f"{field}_{level}"] = dict(shortest={str(d):int((first==d).sum()) for d in (-1,*T.HOLDS)},
                                                    nonmonotone=int(loss.sum()))
            for h, history in enumerate(W.HISTORIES):
                dose_rows.append(dict(level=level,outcome=field,history=int(history),
                                      shortest_tested_hold=int(first[h]),lost_at_longer_hold=int(loss[h])))
    for d in T.HOLDS:
        for arm in ("withdrawn","held"):
            a,b = ((d,arm,level) for level in T.R.LEVELS)
            flips = {field:int((records[a][field]!=records[b][field]).sum()) for field in FLAGS}
            changed = int((ends[a]!=ends[b]).sum())
            flags = [k for k,v in flips.items() if v>2]
            if changed > ends[a].size*.03:
                flags.append("endpoint_classes")
            checks[f"{d}_{arm}"] = dict(discordances=flips,endpoint_classes=changed,flags=flags)
    T.REVIEW.mkdir(parents=True, exist_ok=True)
    csv_write(T.REVIEW / "histories.csv",history_rows)
    csv_write(T.REVIEW / "shortest_holds.csv",dose_rows)
    S.write(T.REVIEW / "assessment.json",dict(counts=counts,paired=contrasts,shortest=dose_results,
                                             checks=checks, runs=runs,
                                             tables={s:S.sha(T.REVIEW/s) for s in ("histories.csv","shortest_holds.csv")}))
    print("Verified paired branches, two same-cell window calculations, and both timesteps.")


if __name__ == "__main__":
    run()
