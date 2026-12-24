"""Freeze a duration-only comparison for both arms of the Saiz late MEK benchmark."""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np

from benchmarks.stage_response import benchmark


OUT = benchmark.REPO / "output/late-meki-contest-v1/work/baseline.json"


def fit_baseline(records, training, config):
    calibration = [r for r in records if r["split"] == "calibration"]
    evaluation = [r for r in records if r["split"] == "evaluation"]
    if not calibration or not evaluation:
        raise ValueError("The prepared split needs calibration and evaluation rows")
    if len({r["Embryo_ID"] for r in records}) != len(records):
        raise ValueError("Duplicate embryo metadata")
    if {r["Experiment"] for r in calibration} & {r["Experiment"] for r in evaluation} or (
        {r["collection_date"] for r in calibration} & {r["collection_date"] for r in evaluation}
    ):
        raise ValueError("Calibration and evaluation litters or dates overlap")
    if set(training) & {r["Embryo_ID"] for r in evaluation}:
        raise ValueError("Evaluation outcomes in calibration input")
    early = benchmark.effects(calibration, {k: v["p_epi"] for k, v in training.items()},
                              config["control"], config["intervention"])
    hours = {e: float(np.mean([r["exposure_hours"] for r in records if r["Experiment"] == e]))
             for e in {r["Experiment"] for r in records}}
    x = np.array([[1., hours[r["experiment"]]] for r in early])
    if np.linalg.matrix_rank(x) != 2:
        raise ValueError("Exposure-duration fit needs distinct calibration durations")
    duration_fit = np.linalg.lstsq(x, [r["effect"] for r in early], rcond=None)[0]
    untreated = float(np.mean([r["control"] for r in early]))

    def predict(row):
        exposure = hours[row["Experiment"]]
        arm = row["Treatment"]
        if arm == config["control"]:
            return untreated
        if arm == config["intervention"]:
            effect = float(np.clip(duration_fit @ [1., exposure], -1., 1.))
            return float(np.clip(untreated + effect, 0., 1.))
        raise ValueError(f"Unexpected endpoint treatment {arm!r}")

    return dict(
        model="exposure_duration",
        untreated_rule="Constant equal-weight mean of the four calibration litter control fractions",
        treatment_rule="Registered equal-litter ordinary least squares treatment contrast versus actual exposure hours; add to the frozen control and clip to [0,1]",
        untreated_fraction=untreated, duration_contrast_coefficients=duration_fit.tolist(),
        calibration_litter_means=[dict(row, exposure_hours=hours[row["experiment"]]) for row in early],
        predictions=[{"Embryo_ID": row["Embryo_ID"], "p_epi": predict(row)} for row in evaluation],
    )


def generate(out):
    config = benchmark.read(benchmark.PROTOCOL)
    prepared = Path(config["root"]) / "prepared"
    manifest = benchmark.read(prepared / "preparation.json")
    if (manifest["protocol_sha256"] != benchmark.digest(benchmark.PROTOCOL)
            or manifest["source_sha256"] != config["source_sha256"]):
        raise ValueError("Prepared split does not match the benchmark protocol and source")
    files = (prepared / "split.json", prepared / "calibration_embryos.json")
    hashes = {str(path): benchmark.digest(path) for path in files}
    if any(hashes[str(path)] != manifest["artifacts"][path.name] for path in files):
        raise ValueError("Prepared split or calibration outcomes differ from their pinned hashes")
    records = benchmark.read(files[0])["records"]
    training = benchmark.read(files[1])
    result = fit_baseline(records, training, config)
    result.update(protocol_sha256=manifest["protocol_sha256"], source_sha256=manifest["source_sha256"],
                  input_hashes=hashes, code_sha256=benchmark.digest(Path(__file__)))
    benchmark.write_new(out, result)
    metadata = {row["Embryo_ID"]: row for row in records}
    counts = Counter((metadata[p["Embryo_ID"]]["Regime"], metadata[p["Embryo_ID"]]["Treatment"])
                     for p in result["predictions"])
    print(f"Frozen baseline entries {len(result['predictions'])}. Arm counts {dict(counts)}")
    print(f"Baseline SHA256 {benchmark.digest(out)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    generate(parser.parse_args().out)
