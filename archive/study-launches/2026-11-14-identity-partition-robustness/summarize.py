"""Solve-free summary of the registered unequal-partition outcomes."""
from pathlib import Path
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[3]
ROOT = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-partition-robustness-v1")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    result = json.loads((ROOT / "result.json").read_text())
    audit = json.loads((ROOT / "independent_audit.json").read_text())
    assert result["complete"] and result["numerical_pass"] and audit["passed"]
    assert audit["result_sha256"] == digest(ROOT / "result.json")
    rows = result["rows"]
    assert len(rows) == 288 and result["selected_outcome_disagreements"] == []
    summary = []
    fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharex=True, sharey=True)
    colors = {"copy_birth": "#555b63", "biased_birth": "#b64d25"}
    for axis, (context, origin) in zip(axes.flat,
            [("shared", "sham"), ("local", "sham"), ("shared", "pulse"), ("local", "pulse")]):
        for arm, offset in [("copy_birth", -.08), ("biased_birth", .08)]:
            minima, maxima, primary = [], [], []
            for pi in range(6):
                alternatives = [v for v in rows if (v["context"], v["origin"], v["arm"], v["pi"]) == (context, origin, arm, pi)]
                assert len(alternatives) == 4
                distance = lambda v: max(max(w) for w in v["selected_distances_to_no_birth"])
                minima.append(min(map(distance, alternatives)))
                maxima.append(max(map(distance, alternatives)))
                v = next(v for v in alternatives if v["source_clock"] == 1 and v["solver"] == "Radau")
                primary.append(distance(v))
                summary.append(dict(context=context, origin=origin, arm=arm, preparation=pi,
                    established_inheritance=all(a["established_inheritance"] for a in alternatives),
                    no_birth_profile_fidelity=all(a["no_birth_profile_fidelity"] for a in alternatives),
                    maximum_distance_primary=distance(v), numerical_range=[minima[-1], maxima[-1]]))
            primary = np.array(primary)
            axis.errorbar(np.arange(6)+offset, primary,
                yerr=[np.maximum(0., primary-minima), np.maximum(0., np.array(maxima)-primary)],
                fmt="o", capsize=3, color=colors[arm], label="Copy concentrations" if arm == "copy_birth" else "Unequal amounts")
        axis.axhline(.01, color="#234d66", linestyle="--", linewidth=1, label="Profile-distance limit")
        axis.set_title(f"{context.capitalize()} ligand; {'G' if origin == 'sham' else 'N'} origin")
        axis.grid(axis="y", alpha=.2)
        axis.set_ylim(-.0004, .014)
        axis.set_xticks(range(6))
    for axis in axes[-1]: axis.set_xlabel("Reused chemical preparation")
    fig.supylabel("Maximum late distance to no birth", x=.015)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False)
    fig.suptitle("Strict retention and regeneration: 6/6 in every group\nQuantitative profile fidelity has one local G exception", fontsize=12)
    fig.tight_layout(rect=(.035, .07, 1, .93))
    out = REPO / "docs/images/identity-partition-robustness"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out.with_suffix(".png"), dpi=180)
    fig.savefig(out.with_suffix(".svg"))
    receipt = dict(version="identity-partition-robustness-summary-v1", new_integrations=0,
        result_sha256=digest(ROOT/"result.json"), audit_sha256=digest(ROOT/"independent_audit.json"),
        source_sha256=digest(Path(__file__)), primary=dict(source_clock=1, solver="Radau"),
        interval="range of nested numerical alternatives, not a confidence interval", rows=summary)
    Path(__file__).with_name("summary.json").write_text(json.dumps(receipt, indent=2)+"\n")


if __name__ == "__main__":
    main()
