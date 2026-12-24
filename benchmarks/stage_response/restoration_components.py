"""Exchange hour-169 concentrations and freeze a forecast for independent preparations."""
import argparse
import itertools
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from benchmarks.stage_response import restoration_state_ligand_cross as cross
from benchmarks.stage_response.fresh_reverse_pulse_score import classify

p, model, restoration = cross.p, cross.model, cross.restoration
LABELS = ("GATA6", "NANOG", "receptor", "ERK")
STUDY = "2026-11-25-restoration-components-fresh"
LAUNCH = p.ROOT / "archive/study-launches" / STUDY
REVIEW = p.ROOT / "archive/study-reviews" / STUDY
OUT = cross.OUT.parent / "restoration-components-fresh-v1"
PROTOCOL = p.ROOT / "docs/restoration_components_fresh_protocol.md"
PIN = LAUNCH / "registration.json"
FORECAST = LAUNCH / "forecast.json"
MASKS = np.array([[(m >> i) & 1 for i in range(4)] for m in range(16)], bool)
END = 1111


def register():
    cross.verify()
    files = [Path(__file__), PROTOCOL, cross.PIN, cross.OUT / "run.json",
             Path(cross.__file__), Path(restoration.__file__), Path(model.__file__)]
    p.write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(),
                           hashes={str(f): p.digest(f) for f in files}))


def check(file):
    for name, digest in cross.read(file)["hashes"].items():
        if p.digest(Path(name)) != digest:
            raise ValueError(f"Changed input {name}")


def final_window(x, rhs, method="DOP853", elapsed=0):
    hours = np.r_[elapsed, np.arange(END-24, END+1)]
    trace = model.solve(x, lambda t, y: rhs(y), method, hours/p.CLOCK)
    if np.max(trace[..., 3]) > 1+1e-8:
        raise ValueError("ERK out of bounds")
    drift = np.max(abs(rhs(trace[-1])/p.BOUNDS), axis=-1)
    return classify(restoration.labels(trace[1:]), drift), trace[-1], drift


def archived_examples():
    xs, ys, keys = [], [], {}
    manifest = cross.read(cross.OUT/"run.json")["hashes"]
    for path in sorted(cross.OUT.glob("fine_*.npz")):
        if p.digest(path) != manifest[path.name]:
            raise ValueError(path)
        with np.load(path) as z:
            x = np.column_stack((z["checkpoint"][:, 0], z["ligand"]))
            y = z["final"]
            for h, c, d, t, marker in zip(z["state_history"], z["state_cell"],
                                          z["ligand_history"], z["ligand_cell"], y, strict=True):
                keys[int(h), int(c), int(d), int(t)] = int(marker)
            xs.append(x)
            ys.append(y)
    return np.concatenate(xs), np.concatenate(ys), keys


def exchange(panel, reference):
    ids, cells, f, _, _, checkpoint, groups = cross.load_source(panel)
    answers, pairing, ends = [], [], []
    method = "RK45" if panel == "rk45" else "DOP853"
    for h, partner in cross.read(cross.PIN)["primary"].items():
        a, b = cross.indices(groups, int(h), [partner])
        # Axes are paired target, component mask, ligand donor (retainer, switcher), recipient, species.
        x = np.where(MASKS[None, :, None, :], checkpoint[a, None], checkpoint[b, None])
        x = np.repeat(x[:, :, None], 2, axis=2)
        lig = np.stack((f[b], f[a]), axis=1)[:, None, :, None]
        rate = (lambda q: restoration.feedback.independent_rates(q, lig, 1., 0.)) if panel=="rk45" else (lambda q: model.target_rhs(q, lig))
        classes, endpoint, _ = final_window(x, rate, method)
        if np.any(classes[..., 0] != classes[..., 1]) or not np.isin(classes, [0, 2]).all():
            raise ValueError(f"Unresolved component intervention in {panel}")
        for m, s in [(0, b), (15, a)]:
            for d, donors in enumerate((b, a)):
                want = [reference[ids[i], cells[i], ids[j], cells[j]] for i, j in zip(s, donors, strict=True)]
                np.testing.assert_array_equal(classes[:, m, d, 0], want)
        answers.append(classes[..., 0])
        pairing.extend(zip(ids[a], cells[a], ids[b], cells[b], strict=True))
        ends.append(endpoint)
    return np.concatenate(answers), np.array(pairing), np.concatenate(ends)


def component_score(y):
    errors = {}
    for m in range(16):
        errors[m] = int((y[:, m] != y[:, 15]).sum() + (y[:, 15-m] != y[:, 0]).sum())
    ordered = [sum(1 << i for i in ids) for n in range(5) for ids in itertools.combinations(range(4), n)]
    valid = [m for m in ordered if errors[m] == 0]
    return errors, [m for m in valid if m.bit_count() == valid[0].bit_count()]


def train():
    check(PIN)
    OUT.mkdir(parents=True, exist_ok=True)
    x, y, reference = archived_examples()
    if not np.isin(y, [0, 2]).all():
        raise ValueError("Unqualified training endpoints")
    panels = {}
    for panel in ("fine", "rk45", "coarse"):
        answer, pairs, end = exchange(panel, reference)
        panels[panel] = answer
        p.save(OUT/f"components_{panel}.npz", classes=answer, pairs=pairs, endpoint=end, masks=MASKS)
    np.testing.assert_array_equal(panels["fine"], panels["rk45"])
    errors, best = component_score(panels["fine"])
    training = OUT/"training.npz"
    p.save(training, x=x, y=y)
    p.write_json(FORECAST, dict(utc=datetime.now(timezone.utc).isoformat(), selected=best[0],
            all_smallest=best, mismatch_counts=errors,
            coarse_differences=int((panels["fine"] != panels["coarse"]).sum()),
            hashes={str(f):p.digest(f) for f in [PIN, training, *sorted(OUT.glob("components_*.npz"))]}))


def predict(x, mask, ligand):
    cols = list(np.flatnonzero(MASKS[mask]))
    if ligand:
        cols.append(4)
    with np.load(OUT/"training.npz") as z:
        train, labels = z["x"][:, cols], z["y"]
    if not cols:
        return np.full(len(x), 2)
    scale = np.ptp(train, axis=0)
    if np.any(scale <= 0):
        raise ValueError("Degenerate training coordinate")
    tree = cKDTree(train/scale)
    return labels[tree.query(x[:, cols]/scale)[1]]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("register", "train"))
    {"register": register, "train": train}[parser.parse_args().stage]()
