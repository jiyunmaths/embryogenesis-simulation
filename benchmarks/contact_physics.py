#!/usr/bin/env python3
"""Saved-data physical-input audit; no simulation or production imports.

Reads literal/cached publisher XLSX values without executing formulas. This is
a retrospective diagnostic, not a prospective mechanical prediction test.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import time
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np

NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def workbook(path):
    """Return sheet -> row -> column -> literal/cached value, with coordinates."""
    with ZipFile(path) as z:
        strings = ["".join(e.itertext()) for e in ET.fromstring(z.read("xl/sharedStrings.xml"))] if "xl/sharedStrings.xml" in z.namelist() else []
        links = {e.attrib["Id"]: e.attrib["Target"] for e in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        out = {}
        for sheet in ET.fromstring(z.read("xl/workbook.xml")).find("m:sheets", NS):
            target = links[sheet.attrib[REL]]
            target = target.lstrip("/") if target.startswith("/") else "xl/" + target
            rows = {}
            for row in ET.fromstring(z.read(target)).findall("m:sheetData/m:row", NS):
                values = {}
                for cell in row:
                    v, kind = cell.find("m:v", NS), cell.attrib.get("t")
                    if kind == "inlineStr":
                        value = "".join(cell.find("m:is", NS).itertext())
                    elif v is None:
                        continue
                    elif kind == "s":
                        value = strings[int(v.text)]
                    elif kind in ("str", "e"):
                        value = v.text
                    else:
                        value = float(v.text)
                        if not math.isfinite(value):
                            raise ValueError("Nonfinite source cell")
                    values[re.sub(r"\d", "", cell.attrib["r"])] = value
                rows[int(row.attrib["r"])] = values
            out[sheet.attrib["name"]] = rows
        return out


def session_means(sheet):
    raw, saved = {}, {}
    for i, r in sheet.items():
        if i == 1:
            continue
        if isinstance(r.get("A"), str) and isinstance(r.get("B"), float) and isinstance(r.get("E"), float):
            raw.setdefault((r["A"], int(r["B"])), []).append([r["D"], r["E"]])
        if isinstance(r.get("F"), str) and isinstance(r.get("G"), float) and isinstance(r.get("K"), float):
            key = (r["F"], int(r["G"]))
            if key in saved:
                raise ValueError("Duplicate session summary")
            saved[key] = [r["H"], r["K"], int(r["N"])]
    if set(raw) != set(saved):
        raise ValueError("Unmatched session records")
    for key, vals in raw.items():
        angle, tension, n = saved[key]
        if n != len(vals) or not np.allclose(np.mean(vals, axis=0), [angle, tension], rtol=1e-10, atol=1e-10):
            raise ValueError("Raw/session summary mismatch")
    return {k: v[1] for k, v in saved.items()}


def static_contrast(book, expected_alpha):
    cm = session_means(book["ExtendedDataFig1f"])
    cc_half = session_means(book["ExtendedDataFig1g"])
    common = sorted(set(cm) & set(cc_half))
    records = []
    for embryo in sorted({e for e, _ in common}):
        key = max(k for k in common if k[0] == embryo)
        alpha = cc_half[key] / cm[key]
        records.append(dict(embryo=embryo, session=key[1], alpha=alpha,
                            effective_contrast_fraction=1-alpha,
                            effective_contrast_nN_per_um=2*(cm[key]-cc_half[key])))
    values = np.array([r["alpha"] for r in records])
    alpha = float(np.median(values))
    if not math.isclose(alpha, expected_alpha, rel_tol=0, abs_tol=1e-14):
        raise ValueError("Existing human target not reproduced")
    rng = np.random.default_rng(20261108)
    draws = np.median(rng.choice(values, size=(2000, len(values)), replace=True), axis=1)
    return dict(n_embryos=len(records), n_sessions=len(common), records=records,
                alpha=alpha, effective_contrast_fraction=1-alpha,
                contrast_bootstrap95=np.quantile(1-draws, [.025, .975]).tolist(),
                median_effective_contrast_nN_per_um=float(np.median([r["effective_contrast_nN_per_um"] for r in records])),
                interpretation="Effective quasi-static interfacial preference; not molecular adhesion energy",
                physical_tensions_present=True, prototype_absolute_energy_scale_calibrated=False,
                mobility_identified=False, rupture_identified=False, film_drainage_identified=False)


def recovery(book):
    layouts = {"ML7": ("ExtendedDataFig4b", [(2, 14, 16, 19), (21, 32, 34, 37), (39, 46, 48, 51)]),
               "EDTA": ("ExtendedDataFig4d", [(2, 15, 17, 20), (22, 31, 33, 36), (38, 48, 50, 53)])}
    result = {}
    for drug, (name, sections) in layouts.items():
        s = book[name]
        records = []
        for col in "BCDEFG":
            means, counts = [], []
            for start, end, mean_row, count_row in sections:
                values = [s[i][col] for i in range(start, end+1) if isinstance(s.get(i, {}).get(col), float)]
                avg = float(np.mean(values))
                if not math.isclose(avg, s[mean_row][col], rel_tol=0, abs_tol=1e-10) or len(values) != s[count_row][col]:
                    raise ValueError("Recovery raw/summary mismatch")
                means.append(avg)
                counts.append(len(values))
            records.append(dict(embryo=s[1][col], column=col, mean_angles_deg=means, contact_counts=counts,
                                recovery_minus_drug_deg=means[2]-means[1], recovery_minus_control_deg=means[2]-means[0]))
        result[drug] = dict(sheet=name, n_embryos=6, records=records,
                            equal_embryo_mean_angles_deg=np.mean([r["mean_angles_deg"] for r in records], axis=0).tolist(),
                            recovery_increases=sum(r["recovery_minus_drug_deg"] > 0 for r in records),
                            same_cohort_as_main_fig2=True, independent_contactwise_join_available=False,
                            force_unloading_trace=False, kinetic_parameters_identified=False,
                            previously_unseen_evaluation=False)
    return result


def rupture_records(book):
    s = book["Sheet1"]
    if s[1]["C"] != "Contact length (µm)" or s[1]["G"] != "Separation force (nN)":
        raise ValueError("Unrecognized rupture units/columns")
    records = []
    for i, r in sorted(s.items()):
        if i == 1 or not isinstance(r.get("G"), float):
            continue
        groups = re.findall(r"DPA\d+", r["A"])
        if len(groups) != 1:
            raise ValueError("Ambiguous source-ID group")
        radius = r["C"] / 2
        if min(radius, r["G"]) <= 0:
            raise ValueError("Nonpositive contact/force")
        expected = [2*np.pi*radius, np.pi*radius**2, r["G"]/radius]
        if not np.allclose(expected, [r["D"], r["E"], r["H"]], rtol=1e-12, atol=1e-10):
            raise ValueError("Diameter/perimeter/area/rupture-tension identity fails")
        records.append(dict(row=i, source_id=r["A"], group=groups[0], age_h=r["B"], radius_um=radius,
                            area_um2=r["E"], force_nN=r["G"], duration_s=r.get("I")))
    if len({r["source_id"] for r in records}) != len(records):
        raise ValueError("Duplicate doublet ID")
    cached = [int(s[5][c]) for c in "MNOPQR"]
    raw_counts = np.histogram([r["age_h"] for r in records], bins=np.arange(0, 14, 2))[0].tolist()
    return records, dict(raw_records=len(records), recorded_durations=sum(r["duration_s"] is not None for r in records),
                         source_id_groups=dict(sorted(Counter(r["group"] for r in records).items())),
                         raw_half_open_2h_bins=raw_counts, cached_2h_counts=cached,
                         cached_counts_equal_raw=cached == raw_counts,
                         article_caption_2h_counts=[9, 7, 19, 25, 15, 13],
                         reported_experiments=13, verified_experimental_group_mapping=False,
                         independent_parent_embryo_mapping=False, force_interval_bounds_available=False)


def grouped_fit(records):
    groups = np.array([r["group"] for r in records])
    radius = np.array([r["radius_um"] for r in records])
    y = np.array([r["force_nN"] for r in records])
    features = {"constant": np.ones(len(y)), "radius": radius, "area": np.pi*radius**2}
    units = {"constant": "nN", "radius": "nN/um", "area": "nN/um^2"}
    unique = sorted(set(groups))

    def fit(x, train):
        counts = Counter(groups[train])
        w = np.array([1/counts[g] for g in groups[train]])
        return float(np.sum(w*x[train]*y[train]) / np.sum(w*x[train]**2))

    models = {}
    for name, x in features.items():
        all_coefficient = fit(x, np.ones(len(y), dtype=bool))
        folds, predictions = [], []
        for group in unique:
            held = groups == group
            coefficient = fit(x, ~held)
            prediction = coefficient*x[held]
            errors = prediction-y[held]
            folds.append(dict(group=group, n=int(sum(held)), coefficient=coefficient,
                              mae_nN=float(np.mean(abs(errors))), mse_nN2=float(np.mean(errors**2))))
            for i, pred in zip(np.flatnonzero(held), prediction):
                predictions.append(dict(source_row=records[i]["row"], group=group, predicted_force_nN=float(pred)))
        models[name] = dict(coefficient=all_coefficient, coefficient_units=units[name],
                            mean_group_mae_nN=float(np.mean([f["mae_nN"] for f in folds])),
                            equal_group_rmse_nN=float(np.sqrt(np.mean([f["mse_nN2"] for f in folds]))),
                            folds=folds, predictions=predictions)
    correlations = {name: float(np.corrcoef(x, y)[0, 1]) for name, x in features.items() if name != "constant"}
    return dict(analysis="retrospective leave-source-ID-group-out sensitivity diagnostic",
                fit="one coefficient, no intercept; each training source-ID group has equal total weight",
                score="mean group MAE; sqrt(mean group MSE); all 88 records retained",
                experimental_unit="one destructive doublet endpoint; parent embryo unknown",
                n_source_id_groups=len(unique), models=models, pearson_correlations=correlations,
                radius_beats_area_mae_groups=sum(a["mae_nN"] < b["mae_nN"] for a, b in zip(models["radius"]["folds"], models["area"]["folds"])),
                prospective_prediction=False, physical_closure_qualified=False,
                biological_acceptance_threshold=None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--input-root", type=Path, help="Override pinned input locations for archived reruns")
    args = parser.parse_args()
    start = time.perf_counter()
    config = json.loads(args.config.read_text())
    if args.output.exists():
        raise FileExistsError("Choose a new output directory")
    args.output.mkdir(parents=True)
    (args.output/"inputs").mkdir()
    books, inventory = {}, []
    for source in config["sources"]:
        path = args.input_root/source["name"] if args.input_root else Path(source["path"])
        if sha(path) != source["sha256"] or path.stat().st_size != source["bytes"]:
            raise ValueError("Pinned source mismatch: " + source["name"])
        destination = args.output/"inputs"/source["name"]
        shutil.copy2(path, destination)
        book = workbook(destination)
        books[source["key"]] = book
        inventory.append(dict(key=source["key"], file=source["name"], url=source["url"],
                              sha256=source["sha256"], bytes=source["bytes"],
                              sheets={k: dict(nonempty_rows=sum(bool(r) for r in s.values()), first_row=s.get(1, {})) for k, s in book.items()}))
    raw, checks = rupture_records(books["mouse_F2"])
    report = dict(schema=1, sources=inventory,
                  human_static=static_contrast(books["human_ED1"], config["existing_alpha"]),
                  human_recovery=recovery(books["human_ED4"]),
                  mouse_source_checks=checks, mouse_records=raw,
                  mouse_scaling=grouped_fit(raw),
                  decision="Physical contact/medium closure remains unqualified; static and rupture targets are distinct",
                  production_changed=False, new_developmental_histories=0,
                  runtime_s=time.perf_counter()-start)
    (args.output/"report.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    (args.output/"sources").mkdir()
    shutil.copy2(__file__, args.output/"sources"/Path(__file__).name)
    shutil.copy2(args.config, args.output/"sources"/"config.json")
    print(json.dumps(dict(raw_doublets=checks["raw_records"], source_id_groups=report["mouse_scaling"]["n_source_id_groups"],
                          models={k: {s: v[s] for s in ("coefficient", "mean_group_mae_nN", "equal_group_rmse_nN")} for k, v in report["mouse_scaling"]["models"].items()},
                          runtime_s=report["runtime_s"]), indent=2))


if __name__ == "__main__":
    main()
