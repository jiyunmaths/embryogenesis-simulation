"""Paired early cavity-growth intervention and control-signal replay."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import traceback
from pathlib import Path

import numpy as np

from embryo import pocket_body as pb, reference_model as rm

MODEL = dict(extra_division_rounds=1, time_unit_s=5760., pump_capacity_um3_s=4.813, activate=9.125)
STOP = 20.
STEPS = (.125, .0625)
ARMS = ("control", "slow", "slow_replay", "control_replay")
PROTOCOL = Path(__file__).resolve().parents[1] / "docs/cavity_growth_rescue_protocol.md"


class SlowGrowth(pb.BodyCavity):
    """Limit water supply for entire hydraulic steps between onset and withdrawal."""

    def lens_step(self, t, *args, **kwargs):
        self.supply_fraction = .5 if self.p.activate <= t < STOP else 1.
        return super().lens_step(t, *args, **kwargs)

    def pump_capacity(self):
        native = super().pump_capacity()
        if native is None:
            raise ValueError("The growth intervention requires finite pump capacity")
        fraction = self.supply_fraction
        return lambda seconds: fraction * native(seconds)


def replay_rows(control):
    # The previous step-end sample, held for the next mechanical interval.
    # At division a new daughter receives her parent's latest sampled reading.
    rows = []
    previous = {}
    step_start = 0.
    for sample in control["raw"]:
        time = sample["t"]
        addresses = sample["addresses"]
        if MODEL["activate"] <= step_start < STOP:
            for address in addresses:
                value = previous[address] if address in previous else previous[address[:-1]]
                rows.append((address, time, value))
        previous = dict(zip(addresses, sample["raw"], strict=True))
        step_start = time
    if not rows:
        raise ValueError("Control does not cover the replay window")
    return tuple(rows)


def filename(out, seed, dt, arm):
    return out / f"{seed}-{dt:g}-{arm}.json"


def save(path, value):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(value, allow_nan=False))
    temp.replace(path)


def simulate(out, seed, dt, arm, device):
    import torch
    torch.set_num_threads(1)
    path = filename(out, seed, dt, arm)
    if path.exists():
        return
    changes = dict(MODEL, gradient_device=device)
    if arm.endswith("_replay"):
        control = json.loads(filename(out, seed, dt, "control").read_text())
        if not control["qualified"]:
            raise ValueError("Replay requires a qualified matched control")
        changes["signal_replay"] = replay_rows(control)
    cls = SlowGrowth if arm.startswith("slow") else pb.BodyCavity
    model = cls(rm.params(seed, dt=dt, **changes))
    print(f"started {seed} dt={dt} {arm}", flush=True)
    result = model.run()
    ledger = result["lens_ledger_pl"]
    throughput = abs(ledger["influx"]) + abs(ledger["efflux"])
    qualified = (not result["lens_status"] and ledger["residual_abs"] <= 1e-5 * throughput + 1e-9
                 and result["envelope_vol_error"] < 1e-9 and result["body_surface_area_max"] == 0.
                 and result["snapshots"][-1]["t"] == rm.END and result["snapshots"][-1]["n"] == 128)
    snapshots = [dict(t=s["t"], water_pl=s["water"] * model.water_pl, share=s["share"],
                      labels=dict(zip(s["addresses"], s["labels"], strict=True)), inner=s["inner"], state=s["state"])
                 for s in result["snapshots"]]
    save(path, dict(seed=seed, dt=dt, arm=arm, qualified=qualified, snapshots=snapshots,
                    raw=model.raw_trace, reading=model.ligand_trace, division=result["division"],
                    body=model.body_log, ledger=ledger, status=result["lens_status"],
                    volume_error=result["envelope_vol_error"], ligand_error=result["max_ligand_error"],
                    surface_area=result["body_surface_area_max"]))
    print(f"finished {seed} dt={dt} {arm} qualified={qualified}", flush=True)


def comparison(control, run):
    signal = []
    exposure = 0.
    last_t = 0.
    for a, b, ca, cb in zip(control["raw"], run["raw"], control["reading"], run["reading"], strict=True):
        t = a["t"]
        if (not np.isclose(t, b["t"], atol=1e-9, rtol=0) or a["addresses"] != b["addresses"]
                or ca["t"] != t or cb["t"] != t):
            raise ValueError("Cannot compare unmatched signal intervals")
        if MODEL["activate"] <= last_t < STOP:
            delta = np.asarray(cb["read"]) - ca["read"]
            exposure += float(np.mean(np.abs(delta))) * (t - last_t)
            signal.append(dict(t=t, maximum_abs=float(np.max(np.abs(delta)))))
        last_t = t
    water = {}
    changes = {}
    disagreements = {}
    previous_control = previous_run = {}
    for a, b in zip(control["snapshots"], run["snapshots"], strict=True):
        if a["t"] != b["t"] or a["labels"].keys() != b["labels"].keys():
            raise ValueError("Cannot compare unmatched lineage snapshots")
        different = [x for x, label in a["labels"].items() if b["labels"][x] != label]
        if a["t"] in (STOP, rm.END):
            water[a["t"]] = dict(control=a["water_pl"], arm=b["water_pl"])
            changes[a["t"]] = different
        for parent, label in previous_control.items():
            kids = (parent + "0", parent + "1")
            if parent not in a["labels"] and all(kid in a["labels"] for kid in kids) and len(parent) == 6:
                disagreements[parent] = dict(first_sample=a["t"], control_mother=label,
                    arm_mother=previous_run[parent], control_daughters=[a["labels"][k] for k in kids],
                    arm_daughters=[b["labels"][k] for k in kids])
        previous_control, previous_run = a["labels"], b["labels"]
    return dict(water=water, changes=changes, daughter_families=disagreements,
                mean_abs_signal=exposure / (STOP - MODEL["activate"]),
                max_abs_signal=max(s["maximum_abs"] for s in signal))


def score(out, dt):
    summaries = {}
    for seed in rm.HISTORIES:
        paths = [filename(out, seed, dt, arm) for arm in ARMS]
        if not all(p.exists() for p in paths):
            continue
        control, slow, rescued, sham = [json.loads(p.read_text()) for p in paths]
        scores = {r["arm"]: comparison(control, r) for r in (slow, rescued, sham)}
        restored = {}
        for t in (STOP, rm.END):
            altered = set(scores["slow"]["changes"][t])
            remaining = set(scores["slow_replay"]["changes"][t])
            restored[t] = dict(restored=sorted(altered - remaining), remaining=sorted(altered & remaining),
                               replay_only=sorted(remaining - altered))
        summaries[seed] = dict(qualified=all(r["qualified"] for r in (control, slow, rescued, sham)),
                               arms=scores, restored=restored)
    save(out / f"summary-{dt:g}.json", summaries)


def run(out, workers, device):
    out.mkdir(parents=True, exist_ok=True)
    files = [Path(__file__), PROTOCOL, Path(pb.__file__), Path(rm.__file__), Path(pb.lc.__file__),
             Path(pb.lens.__file__), Path(pb.ref.__file__),
             *(Path(pb.__file__).parent / name for name in ("power_cell_batch.py", "regulation.py",
                                                         "extracellular_amount.py"))]
    registration = dict(model=MODEL, stop=STOP, dt=STEPS, histories=rm.HISTORIES, arms=ARMS, device=device,
                        hashes={str(p.resolve()): sha256(p.read_bytes()).hexdigest() for p in files})
    registration = json.loads(json.dumps(registration))
    path = out / "registration.json"
    if path.exists() and json.loads(path.read_text()) != registration:
        raise ValueError("Configuration or source differs from registration")
    if not path.exists():
        save(path, registration)
    with ProcessPoolExecutor(workers) as pool:
        for dt in STEPS:
            for arms in (("control", "slow"), ("slow_replay", "control_replay")):
                futures = {(seed, arm): pool.submit(simulate, out, seed, dt, arm, device)
                           for seed in rm.HISTORIES for arm in arms
                           if not arm.endswith("_replay") or all(filename(out, seed, dt, a).exists()
                                                               for a in ("control", "slow"))}
                for (seed, arm), future in futures.items():
                    try:
                        future.result()
                    except Exception:
                        failure = filename(out, seed, dt, arm).with_suffix(".error.txt")
                        failure.write_text(traceback.format_exc())
                        print(f"failed {seed} dt={dt} {arm}: {failure}", flush=True)
            score(out, dt)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()
    run(args.out, args.workers, args.device)
