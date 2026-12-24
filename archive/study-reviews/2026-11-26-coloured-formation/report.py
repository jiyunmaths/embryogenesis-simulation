"""Write a compact report of the completed registered study and its paired recount."""
import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PROTO = ROOT / "docs/coloured_formation_protocol.json"


def main(data, paired, independent, output):
    res = json.loads((data / "result.json").read_text())
    pairs = json.loads(paired.read_text())
    score = json.loads(independent.read_text())
    protocol = json.loads(PROTO.read_text())
    lines = ["# Formation of two marker groups under slowly varying noise", "",
             f"The registered run completed in {res['wall_seconds']/60:.1f} minutes. "
             f"The paired recount verified {pairs['cases_verified']} case archives. "
             f"{pairs['passed_checks']} of {pairs['total_checks']} numerical checks passed.", ""]
    if not res["qualified"]:
        lines.extend(["**The run did not qualify for scientific scoring.** The registered decision rule withholds "
                      "the formation claims when a numerical check fails. The failed checks were "
                      + ", ".join(pairs["failed_checks"]) + ". The runner's raw values remain available for diagnosis.", ""])
    else:
        if not score["agree"] or not pairs["independent_item_agreement"]:
            raise ValueError("Registered decisions disagree")
        good = sum(res["items"].values())
        lines.extend([f"The run qualified. The independent scorer reproduced all ten decisions. "
                      f"{good}/10 registered expectations held at the fine timestep.", ""])
    lines.extend(["Each condition follows the same 48 histories, each starting with 16 coexpressing cells in a shared ligand pool. "
                  "The two simulations for each history use matched random draws. White noise changes independently from one step "
                  "to the next. Slow noise keeps fluctuations correlated over several steps. The noise stops at model time 60. "
                  "Mixed formation requires at least two NANOG-dominant and at least two GATA6-dominant cells in the same "
                  "preparation at time 600. Smaller Ω means stronger fluctuations. The numerical checks include continuation to time 3000.", "",
                  "## Published kinetics with identical ERK sensitivity", "",
                  "| Noise scale Ω | White mixed / 48 | Slow mixed / 48 | Mixed under slow only | Mixed under white only |",
                  "|---:|---:|---:|---:|---:|"])
    for r in pairs["paired"]:
        if r["kinetics"] == "none" and r["gain_cv"] == 0:
            both = r["white_and_slow"]
            lines.append(f"| {r['omega']:g} | {both+r['white_only']} | {both+r['slow_only']} "
                         f"| {r['slow_only']} | {r['white_only']} |")
    if res["qualified"]:
        lines.extend(["", "## Can stronger white noise reproduce the effect?", "",
                      "The multiplier κ is the slow-noise Ω divided by the white-noise Ω that produces the same readout. "
                      "A multiplier above one means the matched white noise must be stronger. One readout is whether both "
                      "groups form. The other is the reproducibility of each cell's outcome across histories that share "
                      "the same set of cell-specific ERK gains (gain coefficient of variation 0.10).", "",
                      "| Readout | Published kinetics | Kin2 × 0.5 | vsn1 × 2 |", "|---|---:|---:|---:|"])
        f = lambda v: "unresolved" if v is None else f"{v:.2f}"
        lines.append("| Reproducibility by gain | " + " | ".join(f(score["kappa_S"][k]) for k in ("none","kin2x0.5","vsn1x2")) + " |")
        lines.append(f"| Both groups, identical sensitivity | {f(score['kappa_both'])} | — | — |")
        lines.extend(["", "An unresolved multiplier can result from a nonmonotone white-noise response or a colored-noise "
                      "target outside the tested white range. The numerical record retains the individual bounds.", "",
                      "## Registered expectations", "",
                      "| Item | Rule | Fine | Coarse |", "|---|---|---|---|"])
        for item, held in res["items"].items():
            lines.append(f"| {item} | {protocol['items'][item].replace('|', '∣')} | {'Met' if held else 'Missed'} "
                         f"| {'Met' if res['items_coarse'][item] else 'Missed'} |")
    lines.extend(["", "These counts are paired simulation histories. They describe the consequences of the chosen circuit, "
                  "shared pool, and imposed fluctuations. They supply no additional embryo recordings.", "",
                  "[Registered protocol](../../../docs/coloured_formation_protocol.json) · [Independent scoring](../../study-launches/2026-11-26-coloured-formation/run/score.json) "
                  "· [Paired history counts and checks](paired.json)", ""])
    with output.open("x") as stream:
        stream.write("\n".join(lines))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("data", "paired", "independent", "output"):
        parser.add_argument(name, type=Path)
    a = parser.parse_args()
    main(a.data, a.paired, a.independent, a.output)
