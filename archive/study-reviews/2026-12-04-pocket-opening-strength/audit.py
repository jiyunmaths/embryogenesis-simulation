"""Verify the replay baselines and evaluate the registered connectivity gate."""
import json

from run import FACTORS, HERE, PRIOR, base, load

verification = load("closure_verification", PRIOR/"verify.py")


def main():
    results = []
    selected = []
    for seed in base.SEEDS:
        candidates = []
        for scale in FACTORS:
            pair = []
            for step in (.5, .25):
                name = f"{seed}-{step:g}-{scale:g}.json"
                row = json.loads((HERE/"branches"/name).read_text())
                if "numerical_failure" in row:
                    result = row
                else:
                    result = dict(verification.audit(row), compliance_factor=scale,
                                  peak_gap_to_length=row["peak_gap_to_length"], peak_lift=row["peak_lift"])
                    if scale == 1.:
                        baseline = json.loads((PRIOR/"branches"/f"{seed}-{step:g}-0.25.json").read_text())
                        assert all(row[k]==baseline[k] for k in baseline), name
                pair.append(result)
                results.append(result)
                print(seed, scale, step, *(result.get(k) for k in
                      ("peak_connected_slits", "maximum_connected_pockets", "longest_three_connected",
                       "final_pools", "final_share", "max_crossing", "peak_gap_to_length", "numerical_failure")),
                      len(result.get("neck_failures", [])))
            if scale != 1. and all("numerical_failure" not in r and r["longest_three_connected"]>=.25-1e-9
                                   and not r["neck_failures"] and not r["max_crossing"] for r in pair):
                candidates.append(scale)
        if candidates:
            selected.append(dict(history=seed, compliance_factor=min(candidates)))
    (HERE/"summary.json").write_text(json.dumps(dict(replays=results, live_candidates=selected),
                                               indent=2, allow_nan=False)+"\n")
    print("Live candidates", selected)


if __name__ == "__main__":
    main()
