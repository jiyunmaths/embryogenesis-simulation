"""Validate interval-resolved ligand replay in history 1313 before testing rescue."""
import argparse
from contextlib import contextmanager
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from benchmarks import cavity_growth_rescue as growth
from embryo import pocket_body as pb, reference_model as rm

SEED, STEP, SUBDIVISIONS = 1313, .0625, 64
START, STOP = growth.MODEL["activate"], growth.STOP
PROTOCOL = growth.PROTOCOL.with_name("cavity_growth_dense_replay_protocol.md")


class IntervalSignal:
    """Record or replay the extracellular part of the routed GRN input."""

    def __init__(self, model, source=None):
        self.model = model
        self.source = source
        self.samples = {}
        self.used = set()

    @contextmanager
    def installed(self):
        original = pb.ref.integrate_grn_interval

        def integrate(net, y0, t, dt, sample_step, clock):
            if not START <= t < STOP:
                return original(net, y0, t, dt, sample_step, clock)
            return self.interval(net, y0, t, dt, clock)

        pb.ref.integrate_grn_interval = integrate
        try:
            yield
        finally:
            pb.ref.integrate_grn_interval = original

    def interval(self, net, y0, start, dt, clock):
        if not isinstance(net, pb.RoutedNetwork):
            raise ValueError("The replay window requires the routed compartment model")
        end = start + dt
        key = f"{start:.9f}"
        addresses = list(self.model.grn_addresses)
        method, rtol, atol = clock
        rhs, jacobian = pb.ref.augmented_rhs, pb.ref.augmented_jacobian
        if self.source is None:
            # Same solver and right-hand side as the native run. Dense output
            # samples its interpolant without using smaller mechanical steps.
            rhs_eval = lambda t, y: rhs(net, y)
            jac_eval = lambda t, y: jacobian(net, y)
        else:
            sample = self.source[key]
            if sample["end"] != end or sample["addresses"] != addresses:
                raise ValueError(f"Control interval or lineage mismatch at t={start}")
            signal = PchipInterpolator(sample["time"], sample["signal"], axis=0, extrapolate=False)
            memory = net.offset.copy()
            net.gain = 0.

            def update_input(t):
                net.offset = memory + signal(t)

            def rhs_eval(t, y):
                update_input(t)
                return rhs(net, y)

            def jac_eval(t, y):
                update_input(t)
                return jacobian(net, y)

        sol = pb.ref.solve_ivp(rhs_eval, (start, end), y0, t_eval=[start, end],
                               method=method, jac=jac_eval, rtol=rtol, atol=atol,
                               dense_output=self.source is None)
        dim = 2 * net.n + net.m
        if (not sol.success or not np.isfinite(sol.y).all()
                or np.any(sol.y[:dim] < -1e-12)):
            raise RuntimeError(f"Invalid GRN integration at t={start}: {sol.message}")
        if self.source is None:
            # Store each interval independently. Its first sample follows any
            # division and geometry remap, including for newly born daughters.
            time = np.linspace(start, end, SUBDIVISIONS + 1)
            amount = sol.sol(time)[2 * net.n:dim]
            signal = net.sense @ (amount / net.capacities[:, None])
            self.samples[key] = dict(end=end, addresses=addresses, time=time.tolist(),
                                     signal=signal.T.tolist())
        else:
            update_input(end)
            self.used.add(key)
        return sol.t, sol.y


def run_arm(arm, device, source=None):
    model_type = growth.SlowGrowth if arm == "slow_replay" else pb.BodyCavity
    model = model_type(rm.params(SEED, dt=STEP, gradient_device=device, **growth.MODEL))
    recorder = IntervalSignal(model, source)
    print(f"started {arm} on {device}", flush=True)
    with recorder.installed():
        result = model.run()
    if source is not None and recorder.used != source.keys():
        raise ValueError("The replay did not consume every recorded interval")
    ledger = result["lens_ledger_pl"]
    throughput = abs(ledger["influx"]) + abs(ledger["efflux"])
    qualified = (not result["lens_status"] and ledger["residual_abs"] <= 1e-5 * throughput + 1e-9
                 and result["envelope_vol_error"] < 1e-9 and result["body_surface_area_max"] == 0.
                 and result["snapshots"][-1]["t"] == rm.END and result["snapshots"][-1]["n"] == 128)
    snapshots = [dict(t=row["t"], labels=dict(zip(row["addresses"], row["labels"], strict=True)),
                      water_pl=row["water"] * model.water_pl, state=row["state"])
                 for row in result["snapshots"]]
    print(f"finished {arm} qualified={qualified}", flush=True)
    return dict(arm=arm, qualified=qualified, snapshots=snapshots, ledger=ledger,
                raw=model.raw_trace, reading=model.ligand_trace, status=result["lens_status"]), recorder.samples


def labels(run):
    return run["snapshots"][-1]["labels"]


def main(out, old, device):
    import torch
    torch.set_num_threads(1)
    print(torch.cuda.get_device_name(device), flush=True)
    out.mkdir(parents=True, exist_ok=True)
    old_reg = json.loads((old / "registration.json").read_text())
    if any(sha256(Path(p).read_bytes()).hexdigest() != h for p, h in old_reg["hashes"].items()):
        raise ValueError("Registered baseline sources have changed")
    archived_paths = [growth.filename(old, SEED, STEP, arm) for arm in ("control", "slow")]
    archived_control, archived_slow = [json.loads(p.read_text()) for p in archived_paths]
    if not all(r["qualified"] for r in (archived_control, archived_slow)):
        raise ValueError("Both archived native runs must pass qualification")
    originals = labels(archived_control)
    changed = sorted(a for a, label in labels(archived_slow).items() if label == -1 and originals[a] == 1)
    if len(changed) != 10:
        raise ValueError("The archived comparison did not identify ten target daughters")
    growth.save(out / "registration.json", dict(seed=SEED, step=STEP, subdivisions=SUBDIVISIONS,
                device=device, device_name=torch.cuda.get_device_name(device), window=[START, STOP],
                source={str(p): sha256(p.read_bytes()).hexdigest()
                        for p in [Path(__file__).resolve(), PROTOCOL, *archived_paths]}, targets=changed))
    control, source = run_arm("record_control", device)
    growth.save(out / "record_control.json", control)
    if not source or min(map(float, source)) != START or max(s["end"] for s in source.values()) != STOP:
        raise ValueError("Signal samples do not span the registered interval")
    with gzip.open(out / "signal.json.gz", "wt") as f:
        json.dump(source, f, allow_nan=False)
    if not control["qualified"] or labels(control) != originals:
        raise ValueError("Recorded native run failed reproduction of the archived control")
    sham, _ = run_arm("control_replay", device, source)
    growth.save(out / "control_replay.json", sham)
    differences = [a for a, label in originals.items() if labels(sham).get(a) != label]
    equivalent = sham["qualified"] and labels(sham) == originals
    report = dict(replay_validated=equivalent, sham_changed=differences, rescued=None)
    growth.save(out / "summary.json", report)
    if not equivalent:
        print("Replay-only control failed the 128-profile gate. Slowed replay held.", flush=True)
        return
    slow, _ = run_arm("slow_replay", device, source)
    growth.save(out / "slow_replay.json", slow)
    if not slow["qualified"]:
        raise ValueError("Slowed replay failed numerical qualification")
    report.update(rescued=[a for a in changed if labels(slow).get(a) == 1],
                  target_profiles={a: labels(slow).get(a) for a in changed},
                  slow_replay_changed=[a for a, label in originals.items() if labels(slow).get(a) != label])
    growth.save(out / "summary.json", report)
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("old", type=Path)
    parser.add_argument("--device", required=True)
    args = parser.parse_args()
    main(args.out, args.old, args.device)
