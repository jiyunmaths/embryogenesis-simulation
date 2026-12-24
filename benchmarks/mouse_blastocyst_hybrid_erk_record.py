"""Record continuous per-cell ligand in the m2 lead blastocyst histories."""

import argparse
from dataclasses import asdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import time
import traceback
from unittest.mock import patch

import numpy as np

from benchmarks import explore_retention as hybrid
from benchmarks.cavity_growth_rescue import save
from embryo import live_cavity as lc, pocket_body as pb, reference_model as rm

HISTORIES = (1313, 1314)
END, STEP = 20., .125
PROTOCOL = Path(__file__).resolve().parents[1] / "docs/mouse_blastocyst_hybrid_erk_protocol.md"


class DenseLigand:
    """Capture the native BDF interpolant without changing the native endpoint."""

    def __init__(self, model):
        self.model = model
        self.intervals = {}
        self.integrate_native = pb.ref.integrate_grn_interval

    def integrate(self, net, y0, t, dt, sample_step, clock):
        if clock[0] != "BDF" or not isinstance(net, pb.RoutedNetwork) or not np.all(net.gain == 1.):
            raise ValueError("Recording expects the native routed BDF circuit with full sensing")
        native = pb.ref.solve_ivp

        def observe(*args, **kwargs):
            sol = native(*args, **kwargs, dense_output=True)
            if sol.success:
                self.record(net, y0, t, dt, sol)
            return sol

        with patch.object(pb.ref, "solve_ivp", observe):
            return self.integrate_native(net, y0, t, dt, sample_step, clock)

    def record(self, net, y0, t, dt, sol):
        start, end = float(t), float(t + dt)
        key = f"{start:.9f}"
        knots = sol.sol.ts
        if key in self.intervals or knots[0] != start or knots[-1] != end:
            raise ValueError("Inconsistent solver and mechanical intervals")
        nodes = np.linspace(knots[:-1], knots[1:], 6)
        q = sol.sol(nodes.ravel())[2*net.n:2*net.n+net.m]
        read = net.sense @ (q / net.capacities[:, None])
        values = read.T.reshape(6, len(knots)-1, net.n)
        if np.any(~np.isfinite(values)) or np.min(values) < 0.:
            raise ValueError("Invalid raw ligand in native BDF interpolation")
        initial = y0[:2*net.n].reshape(2, net.n) / net.volumes
        np.testing.assert_allclose(sol.sol(end), sol.y[:, -1], atol=1e-12, rtol=1e-12)
        self.intervals[key] = dict(end=end, addresses=list(self.model.grn_addresses),
                                   knots=knots.tolist(), values=values.tolist(),
                                   pre_markers=initial.T.tolist(),
                                   offset=np.broadcast_to(net.offset, net.n).tolist())


def build(seed, device, end, progress):
    settings = dict(hybrid.et.SETTINGS, extra_division_rounds=1)
    options = hybrid.BATCHES["m2"]["lead"].copy()
    archived_path = hybrid.OUT / "m2" / f"lead-{seed}.json"
    archived = json.loads(archived_path.read_text())
    if options != archived["job"]["opt"] or STEP != hybrid.DT or archived["error"]:
        raise ValueError("Live configuration differs from the completed m2 lead")
    settings["body_enclosed"] = options["enclosed"]
    beta = options.pop("beta")
    model = hybrid.ExploreCavity(rm.params(seed, dt=STEP, end=end, gradient_device=device, **settings),
                                 beta=beta, inherit=hybrid.et.CH["inherit"], **options)
    model.fgf = False
    model.progress = progress
    return model, archived_path


def compile_frames(model, result, dense):
    frames = []
    for i, (snap, layer, raw, read) in enumerate(zip(
            result["snapshots"], model.layer_trace, model.raw_trace, model.ligand_trace, strict=True)):
        t = snap["t"]
        start = frames[-1]["t"] if i else 0.
        interval = dense[f"{start:.9f}"]
        if (not t == layer["t"] == raw["t"] == read["t"] == interval["end"]
                or snap["addresses"] != raw["addresses"] or snap["addresses"] != interval["addresses"]):
            raise ValueError("Native snapshots, addresses, and dense intervals are misaligned")
        np.testing.assert_allclose(interval["values"][-1][-1], raw["raw"], rtol=0., atol=1e-12)
        np.testing.assert_allclose(interval["offset"], np.subtract(read["read"], raw["raw"]),
                                   rtol=0., atol=1e-12)
        icm = hybrid.tl.classes(layer["u"], layer["v"]) == -1
        frames.append(dict(t=t, addresses=snap["addresses"], labels=snap["labels"], inner=snap["inner"],
                           icm=icm.tolist(), markers=np.asarray(snap["state"])[:, :2].tolist(),
                           raw=raw["raw"], offset=interval["offset"]))
    if len(frames) != len(dense):
        raise ValueError("Some native dense intervals are missing")
    return frames


def run(seed, device, out, preflight):
    import torch

    torch.set_num_threads(1)
    end = STEP * 2 if preflight else END
    start = time.monotonic()
    status = out / f"{seed}-record-status.json"
    progress = out / f"{seed}-record-progress.json"
    output = out / f"{seed}-record.json.gz"
    if output.exists() or status.exists():
        raise FileExistsError(f"A record already exists for {seed}")
    save(status, dict(state="running", seed=seed, end=end, device=device))
    print(f"Started {seed} on {device} through time {end}", flush=True)
    try:
        model, archived_path = build(seed, device, end, progress)
        capture = DenseLigand(model)
        with patch.object(pb.ref, "integrate_grn_interval", capture.integrate):
            result = model.run()
        frames = compile_frames(model, result, capture.intervals)
        ledger = result["lens_ledger_pl"]
        throughput = abs(ledger["influx"]) + abs(ledger["efflux"])
        qualified = (frames[-1]["t"] == end and not result["lens_status"]
                     and result["clock"] == ["BDF", 1e-9, 1e-11]
                     and result["envelope_vol_error"] < 1e-9 and result["max_ligand_error"] < 1e-7
                     and ledger["residual_abs"] <= 1e-5 * throughput + 1e-9)
        if not preflight:
            stages = [r for r in frames if 64 <= len(r["addresses"]) <= 89]
            qualified &= len(stages) == 28 and stages[0]["t"] == 16.625 and stages[-1]["t"] == END
        paths = [__file__, hybrid.__file__, hybrid.et.__file__, hybrid.tl.__file__,
                 hybrid.mbm.__file__, pb.__file__, pb.ref.__file__, lc.__file__, rm.__file__]
        hashes = {str(Path(p).resolve()): sha256(Path(p).read_bytes()).hexdigest() for p in paths}
        wall = time.monotonic()-start
        data = dict(seed=seed, dt=STEP, qualified=bool(qualified), params=asdict(model.p),
                    archived_path=str(archived_path.resolve()), source_sha256=hashes,
                    protocol_sha256=sha256(PROTOCOL.read_bytes()).hexdigest(),
                    frames=frames, dense=capture.intervals, wall=wall,
                    native_solver=result["clock"], hydraulic_status=result["lens_status"], water_ledger=ledger,
                    ligand_error=result["max_ligand_error"], geometry_error=result["envelope_vol_error"],
                    max_crossing=result["max_crossing"], cavity_exterior=result["body_surface_area_max"])
        partial = output.with_suffix(".tmp")
        with gzip.open(partial, "wt", compresslevel=3) as fh:
            json.dump(data, fh, allow_nan=False)
        partial.replace(output)
        save(status, dict(state="completed" if qualified else "unqualified",
                          seed=seed, end=end, wall=wall, file=output.name))
        print(f"Finished {seed} in {wall:.1f} seconds, qualified={qualified}", flush=True)
        if not qualified:
            raise ValueError("The dense capture failed its qualification checks")
    except Exception as exc:
        save(out / f"{seed}-record-failure.json", dict(seed=seed, error=repr(exc), traceback=traceback.format_exc()))
        if not output.exists():
            save(status, dict(state="failed", seed=seed, error=repr(exc)))
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, choices=HISTORIES, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--preflight", action="store_true")
    opt = parser.parse_args()
    opt.out.mkdir(parents=True, exist_ok=True)
    run(opt.seed, opt.device, opt.out, opt.preflight)


if __name__ == "__main__":
    main()
