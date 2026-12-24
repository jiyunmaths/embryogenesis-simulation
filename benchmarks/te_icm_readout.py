"""Measure a feed-forward TE/ICM reporter on unchanged reference histories."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from embryo import live_cavity as lc, pocket_body as pb, reference_model as rm

ROOT = Path(__file__).resolve().parents[1]
STEPS = (.125, .0625)
END, COMPACTION = 9.5, 4.5
TAU_YAP, TAU_CDX2 = .5, 1.5
CUTS = (.35, .5, .65)
DRIVERS = ("polarity", "outside")


class PolarityRecorder(pb.BodyCavity):
    def __init__(self, params):
        super().__init__(params)
        self.inputs = []

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        self.inputs.append((pol.copy(), fit["walls"] > 1e-7))
        return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)


def advance(yap, cdx2, target, duration):
    ey = np.exp(-duration / TAU_YAP)
    ec = np.exp(-duration / TAU_CDX2)
    coupling = TAU_YAP / (TAU_CDX2 - TAU_YAP) * (ec - ey)
    return (target + (yap - target) * ey,
            target + (cdx2 - target) * ec + (yap - target) * coupling)


def replay(rows, driver):
    state = {"": (1., 0.)}
    start = 0.
    result = []
    for row in rows:
        addresses = row["addresses"]
        inherited = np.asarray([state[a] if a in state else state[a[:-1]] for a in addresses])
        t = row["t"]
        duration = max(0., t - max(start, COMPACTION))
        y, c = advance(*inherited.T, np.asarray(row[driver], float), duration)
        state = dict(zip(addresses, zip(y, c), strict=True))
        result.append(dict(t=t, addresses=addresses, inner=row["inner"], yap=y.tolist(), cdx2=c.tolist()))
        start = t
    return result


def capture(seed, step):
    params = rm.params(seed, dt=step, end=END)
    model = PolarityRecorder(params)
    result = model.run()
    if result["lens_status"] or result["body_surface_area_max"] > 0.:
        raise RuntimeError("Reference prefix failed its numerical checks")
    compared = seed == rm.HISTORIES[0]
    if compared:
        control = rm.model(seed, dt=step, end=END).run()
        if result["snapshots"] != control["snapshots"]:
            raise ValueError("Recorder changed reference snapshots")
    records = []
    for snap, (pol, outside) in zip(result["snapshots"], model.inputs, strict=True):
        if len(pol) != len(snap["addresses"]):
            raise ValueError("Polarity and lineage snapshot are misaligned")
        records.append(dict(t=snap["t"], addresses=snap["addresses"], inner=snap["inner"],
                            polarity=pol.tolist(), outside=outside.tolist(), labels=snap["labels"]))
    return dict(seed=seed, step=step, duplicate_match=compared, rows=records,
                readouts={driver: replay(records, driver) for driver in DRIVERS})


def stage_summary(snap):
    inside = np.asarray(snap["inner"], bool)
    by_group = {}
    for name, group in (("inside", inside), ("outside", ~inside)):
        by_group[name] = {"n": int(group.sum())}
        for marker in ("yap", "cdx2"):
            values = np.asarray(snap[marker])[group]
            by_group[name][marker] = dict(mean=float(values.mean()) if len(values) else None,
                                           positive={f"{cut:g}": int((values >= cut).sum()) for cut in CUTS})
    return dict(t=snap["t"], **by_group)


def switching(rows):
    results = {f"{cut:g}": dict(eligible=0, low_before=0, low_at_entry=0, low_after=0, never_low=0) for cut in CUTS}
    prior = {}
    seen = set()
    for index, row in enumerate(rows):
        here = dict(zip(row["addresses"], zip(row["inner"], row["yap"]), strict=True))
        for a, (inside, _) in here.items():
            if not inside or a in seen or a not in prior or prior[a][0]:
                continue
            # Require a fixed duration inside at both timesteps.
            future = []
            last_inside = row["t"]
            for after in rows[index:]:
                if a not in after["addresses"]:
                    break
                j = after["addresses"].index(a)
                if not after["inner"][j]:
                    break
                future.append(after["yap"][j])
                last_inside = after["t"]
            if last_inside - row["t"] < .25 - 1e-9:
                continue
            seen.add(a)
            for cut in CUTS:
                entry = results[f"{cut:g}"]
                entry["eligible"] += 1
                category = ("low_before" if prior[a][1] < cut else "low_at_entry" if future[0] < cut
                            else "low_after" if min(future) < cut else "never_low")
                entry[category] += 1
        prior = here
    return results


def summarize(run):
    report = {}
    for driver, rows in run["readouts"].items():
        stage = {}
        for n in (8, 16, 32):
            panel = [row for row in rows if len(row["addresses"]) == n]
            stage[str(n)] = {"first": stage_summary(panel[0]), "last": stage_summary(panel[-1])}
            if n == 16:
                # The early exception is an embryo-level event anywhere in
                # the model's 16-cell window, alongside endpoint counts.
                stage[str(n)]["outside_yap_low_any"] = {
                    f"{cut:g}": sorted({a for row in panel for a, inner, y in
                                       zip(row["addresses"], row["inner"], row["yap"], strict=True)
                                       if not inner and y < cut}) for cut in CUTS}
        def lineage(snap, parent):
            return [{"address": a, "inner": inner, "yap": y, "cdx2": c}
                    for a, inner, y, c in zip(snap["addresses"], snap["inner"], snap["yap"], snap["cdx2"], strict=True)
                    if a.startswith(parent)]

        late16 = next(r for r in reversed(rows) if len(r["addresses"]) == 16)
        low_outer = {a: {"late16": lineage(late16, a), "late32": lineage(rows[-1], a)}
                     for a in stage["16"]["outside_yap_low_any"]["0.5"]}
        report[driver] = dict(stage=stage, low_outer_lineages=low_outer, tracked_internalization=switching(rows))
    return dict(seed=run["seed"], step=run["step"], duplicate_match=run["duplicate_match"], readouts=report)


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    sources = [Path(__file__), ROOT / "docs/te_icm_readout_protocol.md", Path(pb.__file__),
               Path(lc.__file__), Path(rm.__file__), Path(lc.ref.__file__)]
    registration = dict(seeds=rm.HISTORIES, steps=STEPS, end=END, tau_yap=TAU_YAP, tau_cdx2=TAU_CDX2,
                        model=rm.SETTINGS, pins={p.name: sha256(p.read_bytes()).hexdigest() for p in sources})
    (out / "registration.json").write_text(json.dumps(registration, indent=2))
    runs = []
    with ProcessPoolExecutor(3) as pool:
        tasks = {(seed, step): pool.submit(capture, seed, step) for step in STEPS for seed in rm.HISTORIES}
        for (seed, step), task in tasks.items():
            raw = task.result()
            path = out / f"{seed}-{step:g}.json"
            path.write_text(json.dumps(raw, allow_nan=False))
            runs.append(summarize(raw))
            print(f"finished {seed} at dt={step}", flush=True)
    (out / "summary.json").write_text(json.dumps(runs, indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    run(parser.parse_args().out)
