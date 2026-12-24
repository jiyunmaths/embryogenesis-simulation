"""Score fixed 3D histories against the original late-MEK contest."""

import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from math import isclose, isfinite
from pathlib import Path

from benchmarks.stage_response import benchmark, late_meki_contest as contest


PROTOCOL = benchmark.REPO / "docs/late_meki_replication_protocol.md"
ORIGINAL_HISTORY = "1501"
NEW_HISTORIES = ("1502", "1503", "1504", "1505")
ALL_HISTORIES = (ORIGINAL_HISTORY, *NEW_HISTORIES)
MARKERS = ("nanog_high", "gata6_high", "unresolved")
ARM_FILES = {"Control": "control", "PD03_1": "inhibited-{regime}"}


def original_evidence(original, records, contest_pins):
    lock = contest.verify_lock(original, records, contest_pins)
    lock_hash = benchmark.digest(original / "prediction_lock.json")
    if (original / "evaluation_authorized_by_lock.sha256").read_text().strip() != lock_hash:
        raise ValueError("The original score lacks the matching authorization record")
    plan_path = original / "work" / "full-plan.json"
    full = lock["models"]["full"]["candidate"]
    if benchmark.digest(plan_path) != full["plan_sha256"]:
        raise ValueError("Original full-model plan differs from the locked forecast")
    plan = benchmark.read(plan_path)
    if plan["seeds"] != [int(ORIGINAL_HISTORY)]:
        raise ValueError("The original full-model candidate must be history 1501 only")
    return lock, plan, lock_hash


def check_plan(plan, original_plan, contest_pins):
    if plan["seeds"] != [int(history) for history in NEW_HISTORIES]:
        raise ValueError("Run exactly the four registered new histories")
    if set(plan["windows"]) != set(NEW_HISTORIES):
        raise ValueError("Missing or unexpected replication clocks")
    changed = {"seeds", "windows", "initial_checkpoint"}
    fixed = {key: value for key, value in plan.items() if key not in changed}
    expected = {key: value for key, value in original_plan.items() if key not in changed}
    if fixed != expected:
        raise ValueError("The replication plan changes an original full-model setting")
    if plan["dt"] != 0.0625 or plan["split_sha256"] != contest_pins["split"]:
        raise ValueError("Use the original timestep and metadata split")
    if any(windows != original_plan["windows"][ORIGINAL_HISTORY] for windows in plan["windows"].values()):
        raise ValueError("The replication treatment/endpoint clocks differ from history 1501")
    if any(benchmark.digest(path) != digest for path, digest in plan["pins"].items()):
        raise ValueError("A pinned solver file changed since the original forecast")


def registration_payload(output, original, protocol, plan_path, records, contest_pins):
    lock, original_plan, lock_hash = original_evidence(original, records, contest_pins)
    plan = benchmark.read(plan_path)
    check_plan(plan, original_plan, contest_pins)
    prelaunch_path = output / "prelaunch.sha256"
    prepared = {}
    for line in prelaunch_path.read_text().splitlines():
        digest, filename = line.split(maxsplit=1)
        path = (benchmark.REPO / filename.strip().lstrip("*")).resolve()
        if path in prepared:
            raise ValueError("Duplicate filename in the prelaunch record")
        prepared[path] = digest
    expected = {
        protocol.resolve(): benchmark.digest(protocol),
        plan_path.resolve(): benchmark.digest(plan_path),
        (original / "prediction_lock.json").resolve(): lock_hash,
        (original / "score.json").resolve(): benchmark.digest(original / "score.json"),
    }
    if prepared != expected:
        raise ValueError("The study or original evidence differs from the registered prelaunch checksums")
    registration = dict(
        original_lock_sha256=lock_hash,
        original_score_sha256=expected[(original / "score.json").resolve()],
        original_full_plan_sha256=lock["models"]["full"]["candidate"]["plan_sha256"],
        prelaunch_sha256=benchmark.digest(prelaunch_path),
        replication_plan_sha256=expected[plan_path.resolve()],
        replication_protocol_sha256=expected[protocol.resolve()],
        replication_scorer_sha256=benchmark.digest(__file__),
        original_pins=contest_pins,
        original_history=ORIGINAL_HISTORY,
        new_histories=list(NEW_HISTORIES),
        evaluation_metadata=records,
    )
    return registration, lock, plan


def history_values(candidate, records, histories, pin, plan=None):
    expected_regimes = {row["Regime"] for row in records}
    forecasts = candidate["forecasts"]
    if set(forecasts) != expected_regimes:
        raise ValueError("Missing or unexpected regime predictions")
    values = {history: {} for history in histories}
    for regime, arms in forecasts.items():
        if set(arms) != set(ARM_FILES):
            raise ValueError(f"Missing or unexpected treatment arm in {regime}")
        for treatment, arm in arms.items():
            by_history = arm["by_history"]
            if set(by_history) != set(histories):
                raise ValueError(f"Incomplete history forecasts for {regime}/{treatment}")
            sources = {}
            if set(arm["fractions"]) != set(MARKERS):
                raise ValueError(f"Unexpected marker classes in {regime}/{treatment}")
            for filename, digest in arm["run_sha256"].items():
                path = Path(filename)
                if benchmark.digest(path) != digest:
                    raise ValueError(f"Saved forecast evidence changed: {path}")
                run = benchmark.read(path)
                seed = str(run["seed"])
                if seed in sources or seed not in by_history:
                    raise ValueError(f"Unexpected or duplicate run for history {seed}")
                if run["plan_sha256"] != pin or run["arm"] != ARM_FILES[treatment].format(regime=regime):
                    raise ValueError(f"Unexpected run provenance for history {seed}")
                sources[seed] = run["endpoint"][regime]
            if sources != by_history:
                raise ValueError(f"Forecast endpoints differ from original runs: {regime}/{treatment}")
            for seed, endpoint in by_history.items():
                counts, fractions, total = endpoint["counts"], endpoint["fractions"], endpoint["n_inner"]
                if (set(counts) != set(MARKERS) or set(fractions) != set(MARKERS)
                        or not 0 < total <= endpoint["n_total"] or sum(counts.values()) != total):
                    raise ValueError(f"Invalid endpoint marker census for history {seed}")
                if plan is not None and (
                    endpoint["time"] != plan["windows"][seed][regime]["stop"]
                    or endpoint["n_total"] != plan["max_cells"]
                ):
                    raise ValueError(f"Invalid endpoint clock for history {seed}")
                for marker in MARKERS:
                    value = fractions[marker]
                    if counts[marker] < 0 or not isfinite(value) or value != counts[marker] / total:
                        raise ValueError(f"Invalid marker fraction for history {seed}")
                values[seed][regime, treatment] = fractions["nanog_high"]
            for marker in MARKERS:
                expected = sum(endpoint["fractions"][marker] for endpoint in by_history.values()) / len(histories)
                if not isclose(arm["fractions"][marker], expected, rel_tol=0, abs_tol=1e-15):
                    raise ValueError(f"Invalid averaged {marker} forecast for {regime}/{treatment}")
    return {
        seed: {row["Embryo_ID"]: values[seed][row["Regime"], row["Treatment"]] for row in records}
        for seed in histories
    }


def grouped_forecast(by_history, histories, embryo_ids):
    return {
        embryo: sum(by_history[seed][embryo] for seed in histories) / len(histories)
        for embryo in embryo_ids
    }


def check_candidate(candidate, plan, registration, records, contest_pins):
    plan_hash = registration["replication_plan_sha256"]
    generator = str(Path(__file__).with_name("late_meki_contest_full.py").resolve())
    if candidate["plan_sha256"] != plan_hash or candidate["code_sha256"] != plan["pins"][generator]:
        raise ValueError("The replication forecast does not match its registered generator and plan")
    predicted = contest.values(candidate, contest.MODELS["full"], records, contest_pins)
    by_history = history_values(candidate, records, NEW_HISTORIES, plan_hash, plan)
    expected = grouped_forecast(by_history, NEW_HISTORIES, predicted)
    if any(not isclose(predicted[key], expected[key], rel_tol=0, abs_tol=1e-15) for key in predicted):
        raise ValueError("Embryo forecasts do not reproduce equal-history averaging")
    return by_history


def verify(output, registration, plan, records, contest_pins):
    registration_path = output / "registration.json"
    if benchmark.read(registration_path) != registration:
        raise ValueError("The replication inputs differ from the pre-run registration")
    lock_path = output / "prediction_lock.json"
    lock_hash = benchmark.digest(lock_path)
    if (output / "prediction_lock.sha256").read_text().strip() != lock_hash:
        raise ValueError("The replication lock digest differs from its recorded seal")
    lock = benchmark.read(lock_path)
    if (lock["registration_sha256"] != benchmark.digest(registration_path)
            or lock["original_lock_sha256"] != registration["original_lock_sha256"]
            or lock["original_score_sha256"] != registration["original_score_sha256"]):
        raise ValueError("The replication lock pins a different registration")
    path = output / "frozen" / "full.json"
    if benchmark.digest(path) != lock["new_forecasts_sha256"]:
        raise ValueError("The saved replication forecast bytes changed")
    return lock_hash, check_candidate(benchmark.read(path), plan, registration, records, contest_pins)


def freeze(output, forecasts, registration, plan, records, contest_pins):
    if (output / "prediction_lock.sha256").exists():
        lock_hash, _ = verify(output, registration, plan, records, contest_pins)
        if benchmark.digest(forecasts) != benchmark.read(output / "prediction_lock.json")["new_forecasts_sha256"]:
            raise ValueError("The supplied forecast differs from the existing lock")
        return lock_hash
    registration_path = output / "registration.json"
    if benchmark.read(registration_path) != registration:
        raise ValueError("The replication inputs differ from the pre-run registration")
    raw = forecasts.read_bytes()
    check_candidate(json.loads(raw), plan, registration, records, contest_pins)
    lock_path = output / "prediction_lock.json"
    timestamp = (benchmark.read(lock_path)["locked_at_utc"] if lock_path.exists()
                 else datetime.now(timezone.utc).isoformat())
    lock = dict(
        locked_at_utc=timestamp,
        registration_sha256=benchmark.digest(registration_path),
        new_forecasts_sha256=sha256(raw).hexdigest(),
        original_lock_sha256=registration["original_lock_sha256"],
        original_score_sha256=registration["original_score_sha256"],
        outcomes_previously_opened_in_original_contest=True,
    )
    contest.save_once(output / "frozen" / "full.json", raw)
    contest.save_once(lock_path, contest.json_bytes(lock))
    contest.save_once(output / "prediction_lock.sha256", (benchmark.digest(lock_path) + "\n").encode())
    return verify(output, registration, plan, records, contest_pins)[0]


def observed_litters(scoring, records, config):
    keys = ("regime", "experiment", "date", "control", "treated", "effect")
    observed = [{key: row[key] for key in keys} for row in scoring["litters"]]
    labels = {(row["Regime"], row["Experiment"], row["collection_date"]) for row in records}
    actual = {(row["regime"], row["experiment"], row["date"]) for row in observed}
    if len(observed) != len(labels) or labels != actual:
        raise ValueError("The existing scores do not cover the registered paired experiments")
    for row in observed:
        if (not 0 <= row["control"] <= 1 or not 0 <= row["treated"] <= 1
                or not isclose(row["effect"], row["treated"] - row["control"], rel_tol=0, abs_tol=1e-15)):
            raise ValueError("The existing score has an invalid observed paired contrast")
    return sorted(observed, key=lambda row: (config["evaluation_regimes"].index(row["regime"]),
                                             row["experiment"], row["date"]))


def compare_candidates(results, config):
    primary = config["primary_regime"]
    margin = config["baseline_improvement_margin"]

    def metrics(result):
        regime = next(row for row in result["regimes"] if row["regime"] == primary)
        return dict(primary_effect_absolute_error=abs(regime["error"]),
                    effect_mae=result["effect_mae"], arm_mae=result["arm_mae"])

    errors = {name: metrics(result) for name, result in results.items()}
    improvements = {}
    for name in results.keys() - {"baseline", "core"}:
        improvements[name] = {}
        for reference in ("baseline", "core", "full_1501"):
            if name == reference:
                continue
            delta = {metric: errors[reference][metric] - errors[name][metric] for metric in errors[name]}
            improvements[name][reference] = dict(
                **delta, primary_effect_clears_margin=delta["primary_effect_absolute_error"] >= margin,
                pooled_effect_clears_margin=delta["effect_mae"] >= margin,
            )
    ranks = {metric: sorted(errors, key=lambda name: (errors[name][metric], name)) for metric in errors["baseline"]}
    return dict(improvements=improvements, ranking=ranks)


def score(output, original, original_lock, registration, plan, records, contest_pins, config):
    lock_hash, new_values = verify(output, registration, plan, records, contest_pins)
    contest.save_once(output / "evaluation_authorized_by_lock.sha256", (lock_hash + "\n").encode())
    scoring_bytes = (original / "score.json").read_bytes()
    if sha256(scoring_bytes).hexdigest() != registration["original_score_sha256"]:
        raise ValueError("The original score bytes changed after pin verification")
    original_score = json.loads(scoring_bytes)
    if (original_score["prediction_lock_sha256"] != registration["original_lock_sha256"]
            or original_score["primary_regime"] != config["primary_regime"]
            or original_score["secondary_regime"] != config["secondary_regime"]):
        raise ValueError("Original score does not match its registered prediction lock and regimes")
    embryo_ids = [row["Embryo_ID"] for row in records]
    prior = {name: contest.values(original_lock["models"][name]["candidate"], contest.MODELS[name],
                                  records, contest_pins) for name in ("baseline", "core", "full")}
    by_history = {ORIGINAL_HISTORY: prior["full"], **new_values}
    all_predictions = dict(
        baseline=prior["baseline"], core=prior["core"],
        full_new_four=grouped_forecast(by_history, NEW_HISTORIES, embryo_ids),
        full_all_five=grouped_forecast(by_history, ALL_HISTORIES, embryo_ids),
        **{f"full_{seed}": prediction for seed, prediction in by_history.items()},
    )

    def compare(observed):
        groups = {name: benchmark.effects(records, values, config["control"], config["intervention"])
                  for name, values in all_predictions.items()}
        results = {name: contest.comparisons(config, observed, predicted) for name, predicted in groups.items()}
        return dict(models=results, **compare_candidates(results, config))

    raw = original_score["models"]["baseline"]
    primary = compare(observed_litters(raw, records, config))
    deduplicated = compare(observed_litters(raw["deduplicated"], records, config))
    for label, original_name in (("baseline", "baseline"), ("core", "core"), ("full_1501", "full")):
        original_result = original_score["models"][original_name]
        original_primary = {key: value for key, value in original_result.items() if key != "deduplicated"}
        if primary["models"][label] != original_primary or deduplicated["models"][label] != original_result["deduplicated"]:
            raise ValueError(f"Replication scoring does not reproduce the original {original_name} result")
    scores = dict(
        prediction_lock_sha256=lock_hash,
        original_score_sha256=registration["original_score_sha256"],
        primary_regime=config["primary_regime"],
        secondary_regime=config["secondary_regime"],
        duplicate_rows=original_score["duplicate_rows"],
        new_histories=list(NEW_HISTORIES),
        pooled_histories=list(ALL_HISTORIES),
        equivalence_margin=config["equivalence_margin"],
        effect_improvement_margin=config["baseline_improvement_margin"],
        **primary,
        deduplicated=deduplicated,
    )
    contest.save_once(output / "score.json", contest.json_bytes(scores))
    return scores


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("register", "freeze", "verify", "score"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--original", type=Path, default=contest.DESTINATION)
    parser.add_argument("--protocol", type=Path, default=PROTOCOL)
    parser.add_argument("--forecasts", type=Path)
    args = parser.parse_args()
    if args.output.resolve() == args.original.resolve() or args.original.resolve() in args.output.resolve().parents:
        parser.error("Use a replication output outside the original contest directory")
    config, records, pins = contest.metadata()
    registration, original_lock, plan = registration_payload(args.output, args.original, args.protocol,
                                                               args.plan, records, pins)
    if args.command == "register":
        contest.save_once(args.output / "registration.json", contest.json_bytes(registration))
        print(f"Registered {len(NEW_HISTORIES)} new histories")
    elif args.command == "freeze":
        if args.forecasts is None:
            parser.error("--forecasts is required for freeze")
        print(freeze(args.output, args.forecasts, registration, plan, records, pins))
    elif args.command == "verify":
        print(verify(args.output, registration, plan, records, pins)[0])
    else:
        scores = score(args.output, args.original, original_lock, registration, plan, records, pins, config)
        print(json.dumps({name: {key: item[key] for key in ("effect_mae", "arm_mae")}
                          for name, item in scores["models"].items()}, indent=2))


if __name__ == "__main__":
    main()
