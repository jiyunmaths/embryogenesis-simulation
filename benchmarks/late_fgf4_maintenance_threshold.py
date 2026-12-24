"""Find the maximum uniform cut to the saved late-dose raw FGF4 input."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from benchmarks import late_fgf4_commitment_replay as parent
from benchmarks.stage_response.benchmark import digest, read, write_new


LIVE = parent.late.OUT
OUT = parent.late.half.BENCH / "late-fgf4-maintenance-threshold-v1"
PROTOCOL = parent.late.half.ROOT / "docs/late_fgf4_maintenance_threshold_protocol.md"
COARSE = tuple(i / 20 for i in range(21))
WIDTH = .0001
VARIANTS = {**parent.VARIANTS, "sampled_fourfold": parent.VARIANTS["primary"]}
INPUT_ARM = "late_half"


def with_subframes(rows):
    """Sample the same linear raw inputs four times as often, with births at the original time."""
    frames = [rows[0]]
    for left, right in zip(rows[:-1], rows[1:], strict=True):
        index = parent.exposure.parent_indices(left["addresses"], right["addresses"])
        before = np.asarray(left["raw_fgf4"])[index]
        after = np.asarray(right["raw_fgf4"])
        for i in (1, 2, 3):
            fraction = i / 4
            frames.append(dict(right, t=left["t"] + fraction * (right["t"] - left["t"]),
                               raw_fgf4=(before + fraction * (after - before)).tolist()))
        frames.append(right)
    return frames


def load_history(seed):
    source = LIVE / "runs" / str(seed) / f"{INPUT_ARM}.json"
    record_path = parent.OUT / "runs" / str(seed) / f"{INPUT_ARM}.json"
    result = read(record_path)
    if not result["qualified"] or result["source_sha256"] != digest(source):
        raise ValueError(f"Unqualified source history {seed}")
    rows = read(source)["rows"]
    if [row["t"] for row in rows] != [parent.late.START + i * parent.late.STEP for i in range(89)]:
        raise ValueError(f"Invalid source clock for {seed}")
    roots = tuple(a for a, l, c in zip(rows[0]["addresses"], rows[0]["labels"], rows[0]["cls"], strict=True)
                  if l == -1 and c == "I")
    if not roots or roots != tuple(result["roots"]):
        raise ValueError(f"The tagged cohort differs from the parent replay in {seed}")
    model = parent.late.native.build(seed, parent.late.STEP, parent.late.END, "cpu", None)
    return rows, model.p, model.o, roots, result["first_split_fractions"]


def evaluate(rows, indices, params, options, roots, splits, factor, variant):
    interpolation, fraction, method = variant
    scaled = [dict(row, raw_fgf4=(factor * np.asarray(row["raw_fgf4"])).tolist()) for row in rows]
    trajectory = parent.replay(scaled, params, options, indices, splits, enabled=False, interpolation=interpolation,
                               fraction=fraction, method=method)
    final = trajectory[-1]
    tagged = [i for i, address in enumerate(final["addresses"]) if address.startswith(roots)]

    def losses(row, time, event):
        return [dict(t=time, event=event, address=a, label=int(label), nanog=float(values[0]), gata6=float(values[1]))
                for a, label, values in zip(row["addresses"], row["labels"], row["ng"], strict=True)
                if a.startswith(roots) and label != -1]

    first = losses(trajectory[0], trajectory[0]["t"], "start")
    for left, right, index in zip(trajectory[:-1], trajectory[1:], indices, strict=True):
        if first:
            break
        if len(left["addresses"]) != len(right["addresses"]):
            markers = np.asarray(left["ng"]).T * parent.mechanics.UNIFORM_MARKERS[:, None]
            known = splits if left["t"] == parent.late.START else {}
            start = parent.divided_markers(markers, left["addresses"], right["addresses"], index, params.seed,
                                           options["part"], fraction, known)
            birth = dict(addresses=right["addresses"], labels=parent.exposure.classify(start),
                         ng=start.T / parent.mechanics.UNIFORM_MARKERS)
            first = losses(birth, left["t"], "division")
        if not first:
            first = losses(right, right["t"], "frame")
    return dict(factor=factor, passed=not first, first_losses=first, endpoint_gata6=sum(final["labels"][i] == -1 for i in tagged),
                endpoint_descendants=len(tagged))


def search(rows, params, options, roots, splits, name):
    if name == "sampled_fourfold":
        rows = with_subframes(rows)
    indices = [parent.exposure.parent_indices(a["addresses"], b["addresses"])
               for a, b in zip(rows[:-1], rows[1:], strict=True)]
    cache = {}

    def at(factor):
        if factor not in cache:
            cache[factor] = evaluate(rows, indices, params, options, roots, splits, factor, VARIANTS[name])
        return cache[factor]

    for factor in COARSE:
        at(factor)
    passed = [factor for factor in COARSE if cache[factor]["passed"]]
    failed = [factor for factor in COARSE if not cache[factor]["passed"]]
    if not passed or not failed or max(failed) >= min(passed):
        raise ValueError(f"Expected one transition in the ladder for {params.seed}/{name}")
    lower, upper = max(failed), min(passed)
    while upper - lower > WIDTH:
        middle = (lower + upper) / 2
        if at(middle)["passed"]:
            upper = middle
        else:
            lower = middle
    print(params.seed, name, f"fail {lower:.8f} pass {upper:.8f}", flush=True)
    return dict(passing=cache[upper], failing=cache[lower], ladder=[cache[factor] for factor in sorted(cache)])


def history_threshold(seed):
    rows, params, options, roots, splits = load_history(seed)
    return str(seed), {name: search(rows, params, options, roots, splits, name) for name in VARIANTS}


def verify_factor(seed, factor):
    rows, params, options, roots, splits = load_history(seed)
    result = {}
    for name, variant in VARIANTS.items():
        frames = with_subframes(rows) if name == "sampled_fourfold" else rows
        indices = [parent.exposure.parent_indices(a["addresses"], b["addresses"])
                   for a, b in zip(frames[:-1], frames[1:], strict=True)]
        result[name] = evaluate(frames, indices, params, options, roots, splits, factor, variant)
    return str(seed), result


def run(out, workers):
    prior_plan = parent.OUT / "registration.json"
    prior = read(prior_plan)
    if read(LIVE / "registration.json")["inputs"] != parent.late.sources():
        raise ValueError("The frozen live model does not match its registration")
    for filename, expected in prior["inputs"].items():
        if digest(filename) != expected:
            raise ValueError(f"Qualified parent input changed: {filename}")
    extra = (Path(__file__), PROTOCOL, prior_plan, parent.OUT / "summary.json",
             *(parent.OUT / "runs" / str(seed) / f"{INPUT_ARM}.json" for seed in parent.late.SEEDS))
    pins = {**prior["inputs"], **{str(p.resolve()): digest(p) for p in extra}}
    write_new(out / "registration.json", dict(inputs=pins, seeds=parent.late.SEEDS, source=INPUT_ARM,
                                               variants=VARIANTS, ladder=COARSE, bracket_width=WIDTH))
    with ProcessPoolExecutor(workers) as pool:
        results = dict(pool.map(history_threshold, parent.late.SEEDS))
        primary = max(r["primary"]["passing"]["factor"] for r in results.values())
        factor, limiter, reconstruction = max((r["passing"]["factor"], seed, name)
                                              for seed, history in results.items() for name, r in history.items())
        checks = dict(pool.map(verify_factor, parent.late.SEEDS, [factor] * len(parent.late.SEEDS)))
    if not all(record["passed"] for history in checks.values() for record in history.values()):
        raise ValueError("The cohort did not pass at the conservative factor")
    if any(digest(filename) != expected for filename, expected in pins.items()):
        raise ValueError("Pinned input changed during the threshold replay")
    write_new(out / "summary.json", dict(primary_factor=primary, conservative_factor=factor, limiting_history=limiter,
                                          limiting_reconstruction=reconstruction, histories=results, cohort_check=checks))
    print(f"Cohort passes at factor {factor:.8f}; limiting history {limiter}/{reconstruction}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    run(args.out, args.workers)


if __name__ == "__main__":
    main()
