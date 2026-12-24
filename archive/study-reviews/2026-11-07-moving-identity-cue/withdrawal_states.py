"""Post hoc descriptive withdrawal-state analysis; no simulation or acceptance gate.

Run from the repository with the completed moving-cue study as --root. The only
written artifact is withdrawal_states.json beside this script. All source data
are read without modification. Threshold crossing is not treated as erasure of
intracellular information, an attractor switch, or biological reprogramming.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import pearsonr, spearmanr


REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from embryo.moving_cue_assays import FAMILIES, THRESHOLDS, family_values
from embryo.regulation import RegulatoryNetwork


SCHEMA = "moving-cue-withdrawal-states-posthoc-descriptive-v1"
RECONSTRUCTION_RELATIVE_TOLERANCE = 3e-15


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def summary(values):
    values = np.asarray(values, dtype=float)
    if values.ndim != 2 or values.shape[0] != 3 or not values.shape[1]:
        raise ValueError("A nonempty three-by-cell concentration array is required")
    if not np.isfinite(values).all() or np.any(values <= 0):
        raise ValueError("Positive finite concentrations are required")
    return {name: dict(minimum=float(row.min()), maximum=float(row.max()),
                      natural_log_standard_deviation=float(np.log(row).std(ddof=0)),
                      natural_log_range=float(np.ptp(np.log(row))))
            for name, row in zip(("N", "G", "F"), values)}


def represented_values(row, eta):
    """Reconstruct retained raw-minus-correction stocks, then compartment values."""
    addresses = list(row["addresses"])
    volume = np.asarray(row["volumes"], dtype=float)
    raw = np.asarray(row["paths"]["2"]["amounts"], dtype=float)
    correction = np.asarray(row["paths"]["2"]["correction"], dtype=float)
    recorded = np.asarray(row["paths"]["2"]["concentrations"], dtype=float)
    if raw.shape != (1, 3, len(addresses)) or correction.shape != raw.shape or recorded.shape != raw.shape:
        raise ValueError("A single three-species batch with aligned corrections is required")
    if (len(set(addresses)) != len(addresses) or volume.shape != (len(addresses),) or
            not np.isfinite(volume).all() or np.any(volume <= 0) or
            not np.isfinite(raw).all() or not np.isfinite(correction).all()):
        raise ValueError("Positive finite volumes and unique addresses are required")
    # Retained correction represents raw-correction, rather than raw+correction.
    amount = np.asarray(raw.astype(np.longdouble) - correction.astype(np.longdouble),
                        dtype=float)[0]
    capacities = np.stack((volume, volume, eta * volume))
    actual = amount / capacities
    if not np.isfinite(actual).all() or np.any(actual <= 0):
        raise ValueError("Represented concentrations must be positive and finite")
    concentration_discrepancy = float(np.max(abs(actual / recorded[0] - 1)))
    if concentration_discrepancy > RECONSTRUCTION_RELATIVE_TOLERANCE:
        raise ValueError("Compensated reconstruction differs materially from recorded concentrations")
    family = []
    for address in FAMILIES:
        living = {item for item in addresses if item[:5] == address}
        if living not in ({address}, {address + "0", address + "1"}):
            raise ValueError("Every entry family must contain its mother or its two daughters")
        included = np.array([item[:5] == address for item in addresses])
        # Sum amounts before division; daughters are not averaged equally.
        family.append(amount[:, included].sum(axis=1) /
                      (volume[included].sum() * np.array([1., 1., eta])))
    family = np.stack(family, axis=1)
    helper_discrepancy = float(np.max(abs(family / family_values(row) - 1)))
    if helper_discrepancy > RECONSTRUCTION_RELATIVE_TOLERANCE:
        raise ValueError("Compensated family reconstruction differs materially from saved-data helper")
    return actual, family, dict(recorded_concentration_relative=concentration_discrepancy,
        raw_amount_family_helper_relative=helper_discrepancy)


def labels(values, chemistry):
    model = RegulatoryNetwork(np.eye(values.shape[1]),
        **{key: chemistry[key] for key in ("alpha", "K", "tau_g", "tau_f")})
    return {key: np.asarray(model.classify(values.ravel(), tuple(map(float, key.split("/")))), dtype=int)
            for key in THRESHOLDS}


def correlations(initial, withdrawal, selected):
    first, second = np.log(initial[0, selected]), np.log(withdrawal[0, selected])
    if min(np.std(first), np.std(second)) <= 0:
        raise ValueError("Correlation requires varying positive family concentrations")
    return dict(families=len(selected), pearson=float(pearsonr(first, second).statistic),
                spearman=float(spearmanr(first, second).statistic))


def analyze(root):
    """Return exploratory descriptors, without updating the study or its review."""
    root = Path(root).resolve()
    protocol_path = root / "protocol.json"
    protocol = read(protocol_path)
    config = protocol["config"]
    if config["history"] != 1203:
        raise ValueError("This descriptive analysis is specific to reused history 1203")
    source_protocol = Path(config["source"]) / "protocol.json"
    paths = {str(protocol_path): digest(protocol_path),
             str(source_protocol): digest(source_protocol)}
    chemistry, results = config["chemistry"], {}
    for mode in ("no_division", "division"):
        for clock in ("fine", "refined"):
            key = f"{mode}__high__{clock}"
            path = root / "paths" / key / "history.json"
            history = read(path)
            paths[str(path)] = digest(path)
            initial = history[0]
            candidates = [row for row in history if abs(row["time"] - config["withdrawal"]) < 1e-12]
            if initial["time"] != config["origin"] or len(candidates) != 1:
                raise ValueError("Exact registered source and withdrawal observations are required")
            withdrawal = candidates[0]
            source_actual, source_family, source_comparison = represented_values(initial, chemistry["eta"])
            actual, family, comparison = represented_values(withdrawal, chemistry["eta"])
            source_labels = labels(source_actual, chemistry)
            first = source_labels[THRESHOLDS[0]]
            if (set(initial["addresses"]) != set(FAMILIES) or len(first) != 32 or
                    not all(np.array_equal(first, source_labels[t]) for t in THRESHOLDS) or
                    np.any(first == 0) or np.sum(first == 1) != 16):
                raise ValueError("The declared 32-mother 16/16 unanimous source is required")
            target_addresses = sorted(address for address, profile in zip(initial["addresses"], first) if profile == 1)
            selected = [i for i, address in enumerate(FAMILIES) if address in target_addresses]
            other = [i for i, address in enumerate(FAMILIES) if address not in target_addresses]
            living_target = [i for i, address in enumerate(withdrawal["addresses"])
                             if address[:5] in target_addresses]
            current_labels = labels(actual, chemistry)
            saved_counts, corrected_counts = {}, {}
            for threshold in THRESHOLDS:
                recorded = np.asarray(withdrawal["profiles"][threshold], dtype=int)
                if not np.array_equal(recorded, current_labels[threshold]):
                    raise ValueError("Compensated withdrawal classification differs from saved labels")
                saved_counts[threshold] = {str(profile): int(np.sum(recorded == profile)) for profile in (-1, 0, 1)}
                corrected_counts[threshold] = {str(profile): int(np.sum(current_labels[threshold] == profile))
                                              for profile in (-1, 0, 1)}
            target_n, other_n = family[0, selected], family[0, other]
            results[key] = dict(mode=mode, clock=clock, source_time=float(initial["time"]),
                withdrawal_time=float(withdrawal["time"]),
                living_cells_at_withdrawal=len(withdrawal["addresses"]),
                living_target_cells_at_withdrawal=len(living_target),
                active_divisions_at_withdrawal=len(withdrawal["dividing_ids"]),
                original_maternal_families=32, original_target_families=16,
                target_addresses=target_addresses, living_addresses=list(withdrawal["addresses"]),
                source_actual_cells=summary(source_actual),
                withdrawal_actual_all_cells=summary(actual),
                withdrawal_actual_target_living_cells=summary(actual[:, living_target]),
                withdrawal_all_32_family_means=summary(family),
                withdrawal_16_target_family_means=summary(family[:, selected]),
                withdrawal_16_other_family_means=summary(family[:, other]),
                initial_to_withdrawal_family_log_N_correlations=dict(
                    all_32=correlations(source_family, family, list(range(32))),
                    target_16=correlations(source_family, family, selected),
                    other_16=correlations(source_family, family, other)),
                target_to_other_N_ratio_bounds=dict(
                    minimum=float(target_n.min() / other_n.max()),
                    maximum=float(target_n.max() / other_n.min()),
                    definition="Extrema over every target-family/other-family pair at withdrawal"),
                all_living_cell_profile_counts=corrected_counts,
                recorded_profile_counts=saved_counts,
                reconstruction_checks=dict(source=source_comparison, withdrawal=comparison,
                    relative_tolerance=RECONSTRUCTION_RELATIVE_TOLERANCE),
                family_order=list(FAMILIES),
                source_family_concentrations={name: values.tolist() for name, values in zip(("N", "G", "F"), source_family)},
                withdrawal_family_concentrations={name: values.tolist() for name, values in zip(("N", "G", "F"), family)})
    return dict(schema=SCHEMA, analysis_status="post hoc exploratory descriptive analysis",
        acceptance_gate=False, new_integrations=0, independent_histories=[1203],
        source_root=str(root), source_input_sha256=paths,
        analysis_implementation_sha256={str(Path(__file__).resolve()): digest(__file__),
            str(REPO / "embryo/moving_cue_assays.py"): digest(REPO / "embryo/moving_cue_assays.py"),
            str(REPO / "embryo/regulation.py"): digest(REPO / "embryo/regulation.py")},
        methods=dict(compartment_stock="raw amount minus retained correction, evaluated in longdouble and rounded to float64 once",
            intracellular_concentration="represented amount / cell volume",
            ligand_concentration="represented ligand amount / (eta * cell volume)",
            family_mean="sum represented daughter amounts before dividing by summed family volume or eta-scaled capacity",
            dispersion="Natural-log population standard deviation, ddof=0; families are nested within one history",
            correlation="Pearson and Spearman across original five-bit maternal families; no causal inference or population-level confidence interval"),
        interpretation_limits=[
            "All-cell threshold-category agreement does not establish chemical-state equalization.",
            "This analysis does not establish attractor switching, state erasure, biological reprogramming or autonomous identity.",
            "Living cells and active divisions at withdrawal differ from the final 64-cell endpoint; daughter identities are not substituted for mothers before birth.",
            "The descriptors were selected after inspecting the completed trajectories and are not new acceptance gates.",
            "Source numerical/categorical failures remain unchanged; this analysis does not qualify individual-cell trajectories."],
        results=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    arguments = parser.parse_args()
    output = Path(__file__).with_suffix(".json")
    output.write_text(json.dumps(analyze(arguments.root), indent=2, allow_nan=False) + "\n")
    print(output)
