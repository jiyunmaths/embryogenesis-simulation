"""Freeze a four-hour stage-response forecast, then score it on separately read arms."""
import argparse
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = ROOT / "docs/stage_inhibition_pulse_protocol.md"
WORKBOOK_SHA = "3c398688ec569946ae361f5cb9947ac118164ab2bf338ad88b66a6871365e58a"
# Panel, source label, first/last inclusive embryo rows.
TRAIN = {
    "early_vehicle": ("Fig. 2C", "t=4h", 34, 43),
    "eight_vehicle": ("Fig. 2C", "t=8h", 65, 76),
    "early_inhib": ("Fig.3C", "t=4 hours", 19, 26),
    "eight_inhib": ("Fig.3C", "t=8 hours", 50, 54),
}
TEST = {
    "late_vehicle": ("Fig. 4C", "FGF/ERK inhibition-a", 5, 12),
    "late_inhib": ("Fig. 4C", "FGF/ERK inhibition-c", 32, 47),
}
MARKERS = ("NANOG_positive", "GATA6_positive")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_groups(path, blocks):
    """Only open the worksheets needed by the current phase. Check author summaries."""
    groups = {}
    with ZipFile(path) as book:
        names = ["".join(node.itertext()) for node in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        links = {node.get("Id"): node.get("Target") for node in ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))}
        for sheet in ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet"):
            chosen = [(key, block) for key, block in blocks.items() if sheet.get("name") == block[0]]
            if not chosen:
                continue
            relation = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            target = links[relation]
            tree = ET.fromstring(book.read(target.lstrip("/") if target.startswith("/") else "xl/" + target))
            for key, (_, label, first, last) in chosen:
                cells = {}
                for node in tree.findall(".//{*}c"):
                    addr = node.get("r")
                    row = int(addr.lstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ"))
                    value = node.findtext("{*}v")
                    if first - 3 <= row <= last + 1 and value is not None:
                        cells[addr] = names[int(value)].strip() if node.get("t") == "s" else float(value)
                if cells[f"B{first-3}"] != label or cells[f"B{last+1}"] != "Mean":
                    raise ValueError(f"Source layout differs at {key}")
                if [cells[f"{c}{first-1}"] for c in "CDEF"] != ["EPI", "PRE", "COEX", "ICM"]:
                    raise ValueError(f"Source classes differ at {key}")
                counts = np.array([[cells[f"{c}{row}"] for c in "CDEF"] for row in range(first, last+1)])
                if not (np.isfinite(counts).all() and (counts >= 0).all() and (counts == np.floor(counts)).all()
                        and (counts[:, 3] > 0).all() and np.array_equal(counts[:, :3].sum(axis=1), counts[:, 3])):
                    raise ValueError(f"Invalid count or missing class at {key}")
                fractions = counts[:, :3] / counts[:, 3, None]
                published = [[cells[f"{c}{row}"] for c in "GHI"] for row in range(first, last+1)]
                np.testing.assert_allclose(100 * fractions, published, atol=1e-9, rtol=0)
                np.testing.assert_allclose(100 * fractions.mean(axis=0), [cells[f"{c}{last+1}"] for c in "GHI"],
                                           atol=1e-9, rtol=0)
                groups[key] = counts.astype(int)
    if groups.keys() != blocks.keys():
        raise ValueError("Missing source groups")
    return groups


def marker_fractions(rows):
    return (rows[:, :2] + rows[:, 2, None]) / rows[:, 3, None]


def keyed(vector):
    return {marker: float(value) for marker, value in zip(MARKERS, vector, strict=True)}


def forecast(groups):
    residuals = {}
    for group, rows in groups.items():
        n, g = marker_fractions(rows).mean(axis=0)
        residuals[group] = np.array([1 - n, g])
    c4, c8 = residuals["early_vehicle"], residuals["eight_vehicle"]
    if np.any(c4 == 0) or np.any(c8 == 0) or np.any(residuals["early_inhib"] == 0):
        raise ValueError("Unscorable residual multiplier at a zero denominator")
    q1 = residuals["early_inhib"] / c4
    q2 = (residuals["eight_inhib"] / c8) / q1
    multipliers = {"two_intervals": q2, "stage_invariant": q1, "all_NANOG_only": np.zeros(2)}
    return {
        "q1": keyed(q1), "q2": keyed(q2),
        "late_effect_pp": {k: keyed(100 * np.array([-1, 1]) * c8 * (v - 1)) for k, v in multipliers.items()},
    }


def score(groups, prediction):
    summaries, markers = {}, {}
    for group, rows in groups.items():
        markers[group] = marker_fractions(rows)
        summaries[group] = dict(embryos=len(rows), total_icm=int(sum(rows[:, 3])),
                                mean_marker_fraction=keyed(markers[group].mean(axis=0)),
                                mean_class_fractions=dict(zip(("N_only", "G_only", "both"),
                                                              (rows[:, :3] / rows[:, 3, None]).mean(axis=0))))
    effects = {}
    for window in ("early", "late"):
        effects[window] = 100 * (markers[window+"_inhib"].mean(axis=0) - markers[window+"_vehicle"].mean(axis=0))
    rng = np.random.default_rng(20261121)
    boot = np.zeros((10_000, 2))
    for group, sign in (("late_inhib", 1), ("late_vehicle", -1), ("early_inhib", -1), ("early_vehicle", 1)):
        values = markers[group]
        samples = rng.integers(len(values), size=(len(boot), len(values)))
        boot += sign * 100 * values[samples].mean(axis=1)
    errors = {}
    for model, pp in prediction["late_effect_pp"].items():
        delta = np.abs(np.array([pp[m] for m in MARKERS]) - effects["late"])
        errors[model] = dict(abs_error_pp=keyed(delta), both_within_10pp=bool(np.all(delta <= 10)))
    return {"groups": summaries, "early_effect_pp": keyed(effects["early"]), "late_effect_pp": keyed(effects["late"]),
            "interaction_pp": keyed(effects["late"]-effects["early"]),
            "interaction_embryo_percentile_95_pp": {m: list(np.percentile(boot[:, i], [2.5, 97.5])) for i, m in enumerate(MARKERS)},
            "evaluation": errors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=["forecast", "score"])
    parser.add_argument("workbook", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    pins = {p.name: sha(p) for p in (Path(__file__), PROTOCOL)}
    pins["workbook"] = sha(args.workbook)
    if pins["workbook"] != WORKBOOK_SHA:
        raise ValueError("Unexpected workbook revision")
    train = read_groups(args.workbook, TRAIN)
    prediction = forecast(train)
    record = {"pins": pins, "training_embryos": {k: len(v) for k, v in train.items()}, "forecast": prediction}
    args.out.mkdir(exist_ok=True, parents=True)
    forecast_file = args.out / "forecast.json"
    target = forecast_file
    if args.phase == "score":
        if json.loads(forecast_file.read_text()) != record:
            raise ValueError("Forecast or its source pins changed")
        target = args.out / "score.json"
        test = read_groups(args.workbook, TEST)
        record = {"pins": pins, "forecast_sha256": sha(forecast_file), **score({**train, **test}, prediction)}
    with target.open("x") as out:
        json.dump(record, out, indent=2, allow_nan=False)
        out.write("\n")
    print(target)


if __name__ == "__main__":
    main()
