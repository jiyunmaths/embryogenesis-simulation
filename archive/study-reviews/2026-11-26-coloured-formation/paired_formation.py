"""Recount paired formation histories and numerical checks after the registered run."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def main(data, independent, output):
    res = json.loads((data / "result.json").read_text())
    rows = json.loads((data / "rows.json").read_text())
    scored = json.loads(independent.read_text())
    if scored["qualified"] != res["qualified"]:
        raise ValueError("Independent scorer and runner disagree on qualification")
    if res["qualified"]:
        if not scored["agree"] or not np.isclose(res["brier"], scored["brier"], rtol=0, atol=1e-12):
            raise ValueError("Independent scoring did not reproduce forecast results")
    counts = {}
    pairs = {}
    for r in rows:
        p = data / r["file"]
        if hashlib.sha256(p.read_bytes()).hexdigest() != r["sha"]:
            raise ValueError(f"Case digest changed: {p.name}")
        with np.load(p) as z:
            if z["times"][-1] != 600:
                raise ValueError("Final time differs")
            ids = z["histories"]
            end = z["cls"][:, -1]
        if list(ids) != list(range(48)) or end.shape != (2, 48, 16):
            raise ValueError("Unexpected history roster or dimensions")
        formed = np.all([(end == c).sum(axis=-1) >= 2 for c in (0, 1)], axis=0)
        k, omega, cv, noise, tau = r["task"]
        name = p.stem
        counts[name] = dict(fine=int(formed[0].sum()), coarse=int(formed[1].sum()),
                            classification_disagreements=int(np.sum(formed[0] != formed[1])))
        if name in res.get("values", {}):
            np.testing.assert_allclose(formed[0].mean(), res["values"][name]["both"], atol=1e-12)
            np.testing.assert_allclose(formed[1].mean(), res["values_coarse"][name]["both"], atol=1e-12)
        if noise == "white" or np.isclose(tau, 4.72 / 2.1):
            pairs.setdefault((k, omega, cv), {})[noise] = formed[0]
    matched = []
    for (k, omega, cv), arms in sorted(pairs.items()):
        if len(arms) != 2:
            continue
        w, c = arms["white"], arms["coloured"]
        matched.append(dict(kinetics=k, omega=omega, gain_cv=cv, histories=len(w),
                            white_and_slow=int((w & c).sum()), white_only=int((w & ~c).sum()),
                            slow_only=int((~w & c).sum()), neither=int((~w & ~c).sum())))
    if res["gates"].get("complete") and (len(counts) != 68 or len(matched) != 30):
        raise ValueError("Mismatch in registered pairs")
    with output.open("x") as f:
        json.dump(dict(qualified=res["qualified"], independent_item_agreement=scored["agree"],
                       passed_checks=sum(res["gates"].values()), total_checks=len(res["gates"]),
                       failed_checks=[k for k, v in res["gates"].items() if not v],
                       cases_verified=len(counts), matching_conditions=len(matched), paired=matched,
                       per_case=counts), f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("data", "independent", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    main(args.data, args.independent, args.output)
