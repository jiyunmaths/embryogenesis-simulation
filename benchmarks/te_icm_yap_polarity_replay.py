"""Integrate YAP along archived exponential polarity trajectories."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

from scipy.optimize import brentq

from benchmarks import te_icm_partial_inheritance_refinement as ref
from benchmarks import te_icm_readout as te


RATE = 1. / te.TAU_YAP
DOSES = (.3175, .3325)
COARSE, FINE = .03125, .015625
ABS_TOL, REL_TOL = .005, .20


def evolving_yap(y0, p0, polarity_rate, elapsed):
    ey = math.exp(-RATE * elapsed)
    ep = math.exp(-polarity_rate * elapsed)
    return 1. + (y0 - 1.) * ey + (p0 - 1.) * RATE * (ep - ey) / (RATE - polarity_rate)


def classify_spans(y0, p0, p1, span, below):
    rate = -math.log((1. - p1) / (1. - p0)) / span
    if not -1e-10 <= rate <= te.lc.ref.K_POL + 1e-10:
        raise ValueError(f"Exposed polarity rate out of range: {rate}")

    def value(t):
        return evolving_yap(y0, p0, rate, t)

    def gradient(t):
        return RATE * (1. + (p0 - 1.) * math.exp(-rate * t) - value(t))

    cuts = [0., span]
    if gradient(0.) * gradient(span) < 0.:
        cuts.insert(1, brentq(gradient, 0., span))
    bounds = [0.]
    for a, b in zip(cuts[:-1], cuts[1:], strict=True):
        fa, fb = value(a) - ref.CUTOFF, value(b) - ref.CUTOFF
        if fa * fb < 0.:
            bounds.append(brentq(lambda t: value(t) - ref.CUTOFF, a, b))
        bounds.append(b)
    spans = [(a, b) for a, b in zip(bounds[:-1], bounds[1:], strict=True)
             if ((value((a + b) / 2.) < ref.CUTOFF) == below)]
    return value(span), spans


def initial_yap(pair):
    row = pair["observations"][0]
    duration = row["t"] - pair["split"]["time"]
    recovered = [row[f"{side}_polarity"] +
                 (row[f"{side}_yap"] - row[f"{side}_polarity"]) * math.exp(RATE * duration)
                 for side in ("deprived", "retained")]
    if not math.isclose(*recovered, abs_tol=1e-12, rel_tol=0.):
        raise ValueError("Sisters did not inherit the same maternal YAP score")
    return recovered[0]


def replay_pair(pair, fraction, maternal=None):
    split = pair["split"]
    start = split["time"]
    maternal = initial_yap(pair) if maternal is None else maternal
    yd = yr = maternal
    pd, pr = fraction * split["mother_polarity"], split["mother_polarity"]
    low, paired, samples = [], [], []
    for row in pair["observations"]:
        if not row["continuous_outside"] or not row["sister_outside"]:
            raise ValueError("Earlier-born replay requires both sisters exposed throughout")
        end = row["t"]
        qd, qr = row["deprived_polarity"], row["retained_polarity"]
        yd, below = classify_spans(yd, pd, qd, end - start, below=True)
        yr, above = classify_spans(yr, pr, qr, end - start, below=False)
        for a, b in below:
            ref.append_interval(low, (start + a, start + b))
        if row["n"] == 16:
            for a, b in below:
                for c, d in above:
                    if max(a, c) < min(b, d):
                        ref.append_interval(paired, (start + max(a, c), start + min(b, d)))
            if yd < ref.CUTOFF <= yr:
                samples.append(end)
        start, pd, pr = end, qd, qr
    if start != 7.5:
        raise ValueError("Earlier-born track ended before t = 7.5")
    return dict(daughter=split["deprived"], maternal_yap=maternal,
                exact16=paired, outside=low, sampled=samples)


def dwell(record):
    return sum(end - start for start, end in record["exact16"])


def agreement(coarse, fine):
    a, b = dwell(coarse), dwell(fine)
    change = abs(a - b)
    lower = min(a, b)
    return dict(duration_delta=change, relative_delta=change / lower if lower else None,
                pass_gate=(bool(a) == bool(b) and change <= ABS_TOL and change <= REL_TOL * lower))


def read_branch(root, folder, seed, fraction, dt):
    dir_path = root / folder
    path = dir_path / f"{seed}-{fraction:.4f}.json"
    raw = path.read_bytes()
    branch = json.loads(raw)
    if (branch["seed"], branch["step"], branch["fraction"]) != (seed, dt, fraction):
        raise ValueError(f"Unexpected branch metadata for {path}")
    return {p["split"]["deprived"]: p for p in branch["traces"]
            if p["split"]["time"] == ref.FIRST_SPLIT}, sha256(raw).hexdigest()


def run(root, output):
    result, pins = [], {}
    for fraction, folder in zip(DOSES, ("te-icm-apical-cutoff-v1", "te-icm-apical-cutoff-substep-v1"), strict=True):
        for seed in te.rm.HISTORIES:
            coarse, cp = read_branch(root, folder, seed, fraction, COARSE)
            fine, fp = read_branch(root, "te-icm-apical-edge-refinement-v1", seed, fraction, FINE)
            pins[f"{seed}-{fraction:g}"] = [cp, fp]
            if coarse.keys() != fine.keys() or len(fine) != 4:
                raise ValueError("Earlier-born cohort changed")
            for daughter in sorted(fine):
                c = replay_pair(coarse[daughter], fraction)
                f = replay_pair(fine[daughter], fraction)
                anchored = replay_pair(coarse[daughter], fraction, maternal=f["maternal_yap"])
                result.append(dict(seed=seed, fraction=fraction, daughter=daughter, coarse=c, fine=f,
                                   anchored_coarse=anchored, gate=agreement(c, f)))
    output.write_text(json.dumps(dict(
        reference_steps=[COARSE, FINE], source_pins=pins,
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        passed=all(r["gate"]["pass_gate"] for r in result), records=result,
    ), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.root, args.output)
