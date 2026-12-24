"""Replay ERK accumulation on fixed, densely recorded m2 lead ligand inputs."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks import mouse_blastocyst_erk_exposure as erk
from embryo.live_cavity import LiveCavityParams


SEEDS = (1313, 1314)
START, STOP, DT = 9.125, 20., .125
STAGE = (64, 89)
BALANCE_TARGET = .18
ABSCISSA = np.linspace(0., 1., 6)
SAMPLE_MATRIX = np.vander(ABSCISSA, increasing=True)


class BDFSignal:
    """Reconstruct each accepted solver segment on its own unit time interval."""

    def __init__(self, knots, values):
        self.knots = np.asarray(knots, float)
        values = np.asarray(values, float)
        if (self.knots.ndim != 1 or self.knots.size < 2
                or values.ndim != 3 or values.shape[:2] != (len(ABSCISSA), self.knots.size - 1)
                or not np.isfinite(self.knots).all() or not np.isfinite(values).all()):
            raise ValueError("Invalid BDF dense data dimensions or values")
        widths = np.diff(self.knots)
        if np.any(widths <= 0) or np.min(values) < -1e-10:
            raise ValueError("Invalid BDF substep order or negative sampled ligand")
        np.testing.assert_allclose(values[-1, :-1], values[0, 1:], rtol=0., atol=1e-10)
        self.first, self.last = values[0, 0], values[-1, -1]
        self.inverse_widths = 1. / widths
        coefficients = np.linalg.solve(SAMPLE_MATRIX, values.reshape(len(ABSCISSA), -1))
        self.coefficients = coefficients.reshape(values.shape).transpose(1, 0, 2)

    def __call__(self, t):
        if t <= self.knots[0]:
            return self.first
        if t >= self.knots[-1]:
            return self.last
        segment = np.searchsorted(self.knots, t, side="right") - 1
        u = (t - self.knots[segment]) * self.inverse_widths[segment]
        return np.polynomial.polynomial.polyval(u, self.coefficients[segment])


def recorded_signal(prev, _nxt, _indices, signals, _interpolate):
    return signals[prev.t]


def load_records(path, seed):
    with gzip.open(path, "rt") as handle:
        source = json.load(handle)
    return decode_records(source, seed)


def decode_records(source, seed):
    if source["seed"] != seed or source["dt"] != DT or not source["qualified"]:
        raise ValueError(f"Unqualified or incorrectly identified native run for {seed}")
    params = LiveCavityParams(**source["params"])
    if (params.seed != seed or params.dt != DT or params.commit_strength <= 0
            or params.commit_lock_nanog or params.signal_treatment or params.signal_replay):
        raise ValueError("Recorded parameters are incompatible with the untreated ERK replay")

    samples, icm_masks = [], []
    for frame in source["frames"]:
        t = frame["t"]
        if not START <= t <= STOP:
            continue
        addresses = tuple(frame["addresses"])
        n = len(addresses)
        inner, icm, labels = (np.asarray(frame[key]) for key in ("inner", "icm", "labels"))
        markers, raw, offset = (np.asarray(frame[key], float) for key in ("markers", "raw", "offset"))
        if (n != len(set(addresses)) or markers.shape != (n, 2)
                or any(row.shape != (n,) for row in (inner, icm, labels, raw, offset))
                or not np.isin(inner, (0, 1)).all() or not np.isin(icm, (0, 1)).all()
                or not np.isin(labels, (-1, 0, 1)).all()
                or not all(np.isfinite(row).all() for row in (markers, raw, offset))):
            raise ValueError(f"Misaligned cells, markers or masks at {t}")
        samples.append(erk.Sample(t, addresses, inner.astype(bool), markers.T, labels, raw, offset))
        icm_masks.append(icm.astype(bool))
    expected = np.arange(START, STOP + DT, DT).tolist()
    if [sample.t for sample in samples] != expected:
        raise ValueError("Expected an unbroken 9.125–20 trajectory at step 0.125")
    scored = [sample for sample in samples if STAGE[0] <= len(sample.addresses) <= STAGE[1]]
    if len(scored) != 28 or scored[0].t != 16.625 or scored[-1].t != STOP:
        raise ValueError("The native run did not follow the matched m2 stage schedule")

    signals, transfer_error, endpoint_error = {}, 0., 0.
    for prev, nxt in zip(samples[:-1], samples[1:], strict=True):
        row = source["dense"][f"{prev.t:.9f}"]
        signal = BDFSignal(row["knots"], row["values"])
        if (row["end"] != nxt.t or tuple(row["addresses"]) != nxt.addresses
                or signal.knots[0] != prev.t or signal.knots[-1] != nxt.t
                or signal.last.shape != nxt.raw.shape):
            raise ValueError(f"Misaligned BDF ligand interval ending at {nxt.t}")
        indices = erk.parent_indices(prev.addresses, nxt.addresses)
        before = np.asarray(row["pre_markers"], float)
        if before.shape != (len(nxt.addresses), 2):
            raise ValueError("Missing or misaligned post-division state")
        np.testing.assert_allclose(before, prev.markers[:, indices].T, atol=1e-10, rtol=0.)
        np.testing.assert_allclose(row["offset"], nxt.offset, atol=1e-10, rtol=0.)
        np.testing.assert_allclose(signal.last, nxt.raw, atol=1e-10, rtol=0.)
        transfer_error = max(transfer_error, float(np.max(abs(before - prev.markers[:, indices].T))))
        endpoint_error = max(endpoint_error, float(np.max(abs(signal.last - nxt.raw))))
        signals[prev.t] = signal
    input_audit = dict(intervals=len(signals), segments=sum(len(s.knots) - 1 for s in signals.values()),
                       max_marker_transfer_error=transfer_error, max_ligand_endpoint_error=endpoint_error)
    return samples, icm_masks, signals, params, input_audit, Path(source["archived_path"])


def proportions(samples, rows):
    result = erk.stage_score(samples, rows, STAGE, anatomical=True)
    result["cell_observations"] = sum(int(s.inner.sum()) for s in samples
                                      if STAGE[0] <= len(s.addresses) <= STAGE[1])
    if result["mean_fraction"] is None:
        result.update(gata6_minus_nanog=None, distance_to_target=None)
    else:
        n, g, _ = result["mean_fraction"]
        result.update(gata6_minus_nanog=g-n, distance_to_target=abs(g-n-BALANCE_TARGET))
    return result


def compare(instant, accumulated):
    if instant["mean_fraction"] is None or accumulated["mean_fraction"] is None:
        return None
    delta = [a-b for a, b in zip(accumulated["mean_fraction"], instant["mean_fraction"], strict=True)]
    toward = instant["distance_to_target"] - accumulated["distance_to_target"]
    return dict(delta_fraction=delta, reduction_in_balance_error=toward, improved=delta[1] > 0 and toward > 0)


def archived_stage(path, seed):
    payload = path.read_bytes()
    archive = json.loads(payload)
    if (archive["job"]["seed"] != seed or archive["job"]["arm"] != "lead"
            or archive["job"]["batch"] != "m2" or archive["reached"] < STOP):
        raise ValueError("Historical stage comparison requires the archived m2 lead for this seed")
    scores = {}
    for scope, key, marker in (("icm", "cls", "I"), ("inside", "inner", "1")):
        frames, rows = [], []
        for row in archive["rows"]:
            if not STAGE[0] <= row["n"] <= STAGE[1]:
                continue
            addresses = tuple(row["addresses"])
            mask = np.fromiter((code == marker for code in row[key]), bool)
            frames.append(erk.Sample(row["t"], addresses, mask, None, None, None, None))
            rows.append(dict(labels=np.asarray(row["labels"]),
                             markers=np.asarray(row["ng"]).T * erk.SCALE[:, None]))
        if len(frames) != 28:
            raise ValueError("Historical m2 lead lacks its full 64–89-cell stage")
        scores[scope] = proportions(frames, rows)
    return dict(path=str(path), sha256=sha256(payload).hexdigest(), **scores)


def score_history(directory, seed, save_trace):
    source = directory / f"{seed}-record.json.gz"
    samples, masks, signals, params, input_audit, archive = load_records(source, seed)
    icm_samples = [replace(sample, inner=mask) for sample, mask in zip(samples, masks, strict=True)]
    result = dict(seed=seed, source_sha256=sha256(source.read_bytes()).hexdigest(),
                  input_audit=input_audit, archived_m2=archived_stage(archive, seed), branches={})
    trace = {}
    for rule, exposure in (("instant", False), ("accumulated", True)):
        options = dict(clock=True, exposure=exposure, params=params, interval_signal=recorded_signal)
        frames, offsets = erk.replay(samples, signals, seed, **options)
        audited, _ = erk.replay(samples, signals, seed, method="Radau", **options)
        numerical = erk.compare_solvers(frames, audited)
        numerical["qualified"] = numerical["label_differences"] == 0 and numerical["max_normalized"] <= 5e-6
        result["branches"][rule] = dict(solver_audit=numerical, icm=proportions(icm_samples, frames),
                                        inside=proportions(samples, frames))
        if not exposure:
            audit = erk.native_audit(samples, frames, offsets, lambda _: True)
            audit["strict_absolute_pass"] = audit["max_absolute"] <= 2e-5
            audit["qualified"] = audit["label_differences"] == 0 and audit["max_normalized"] <= .002
            result["native_audit"] = audit
            if not audit["qualified"] or not numerical["qualified"]:
                result["qualified"] = False
                return result
        if save_trace:
            trace[rule] = [dict(updated, icm=mask.tolist())
                           for updated, mask in zip(erk.labelled_trace(samples, frames), masks, strict=True)]

    result["qualified"] = all(branch["solver_audit"]["qualified"] for branch in result["branches"].values())
    result["comparison"] = {scope: compare(result["branches"]["instant"][scope],
                                           result["branches"]["accumulated"][scope])
                            for scope in ("icm", "inside")}
    if save_trace:
        with gzip.open(directory / f"{seed}-marker-replays.json.gz", "wt") as handle:
            json.dump(trace, handle, allow_nan=False)
    return result


def equal_history_mean(histories):
    return {
        scope: {
            rule: np.mean([h["branches"][rule][scope]["mean_fraction"] for h in histories], axis=0).tolist()
            for rule in ("instant", "accumulated")
        }
        for scope in ("icm", "inside")
        if all(h["comparison"][scope] is not None for h in histories)
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seed", type=int, choices=SEEDS, nargs="+", default=SEEDS)
    parser.add_argument("--traces", action="store_true", help="Save full marker trajectories in addition to scores")
    args = parser.parse_args()
    seeds = tuple(sorted(set(args.seed)))
    with ProcessPoolExecutor(max_workers=len(seeds)) as pool:
        jobs = [pool.submit(score_history, args.out, seed, args.traces) for seed in seeds]
        histories = [job.result() for job in jobs]
    summary = dict(stage=STAGE, gata6_minus_nanog_target=BALANCE_TARGET, histories=histories)
    passed = all(item["qualified"] and item["comparison"]["icm"] is not None for item in histories)
    summary["both_histories_improved"] = (all(item["comparison"]["icm"]["improved"] for item in histories)
                                           if passed and seeds == SEEDS else None)
    if passed and seeds == SEEDS:
        summary["equal_history_mean_fraction"] = equal_history_mean(histories)
    name = "summary.json" if seeds == SEEDS else f"{seeds[0]}-summary.json"
    target = args.out / name
    temporary = target.with_suffix(".tmp")
    temporary.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    temporary.replace(target)
    print(target, flush=True)
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
