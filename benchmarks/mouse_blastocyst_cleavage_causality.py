"""Test first wet cleavage by delaying it or starting daughters near the old generator."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks import mouse_blastocyst_cleavage_replay as replay
from benchmarks.inner_expulsion_pilot import write
from benchmarks.mouse_division_fit_recovery import _preserve_power
from embryo import live_cavity as lc

OUT = replay.mbm.early.BENCH / "mouse-blastocyst-cleavage-causality-v1"
LOCAL_SCALE = 1. / 8.
DELAY = .25
CUTS = (9.5, 10.5)
CONTACT_EPS = 1e-7
ARMS = ("native", "no_cut", "local")


def local_birth_sites(placed, old_sites, mothers, count, bodies, old_fit):
    """Keep the native axis and initialize a split near the maternal power generator."""
    second = np.arange(count + bodies, count + bodies + len(mothers))
    half = .5 * LOCAL_SCALE * (placed[second] - placed[mothers])
    shifted = placed.copy()
    shifted[mothers] = old_sites[mothers] - half
    shifted[second] = old_sites[mothers] + half
    weights = old_fit["weights"]
    anchors = old_fit["vol_ctrs"][mothers]
    inherited = np.r_[weights[:count], weights[mothers], weights[count:]].copy()
    inherited[mothers] = _preserve_power(weights[mothers], anchors, old_sites[mothers], shifted[mothers])
    inherited[count:count + len(mothers)] = _preserve_power(weights[mothers], anchors, old_sites[mothers],
                                                           shifted[second])
    return shifted, inherited


def contact_changes(before, after, mothers, cell_count, body_count):
    """Collapse sister faces back onto the maternal indices, including lumen contacts."""
    collapse = np.r_[np.arange(cell_count), mothers, cell_count + np.arange(body_count)]
    combined = np.zeros_like(before)
    np.add.at(combined, (collapse[:, None], collapse[None, :]), after)
    np.fill_diagonal(combined, 0.)
    upper = np.triu_indices(len(before), 1)
    old, new = before[upper], combined[upper]
    return dict(area_l1_relative=float(np.abs(new - old).sum() / max(old.sum(), 1e-15)),
                lost_edges=int(np.count_nonzero((old > CONTACT_EPS) & (new <= CONTACT_EPS))),
                gained_edges=int(np.count_nonzero((old <= CONTACT_EPS) & (new > CONTACT_EPS))))


def instrument_division(model, arm, log):
    native_divide = model.divide

    def divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluid):
        t = model.snapshots[-1]["t"]
        count, bodies = len(addresses), model.nb
        if not bodies:
            raise RuntimeError("The wet cleavage assay requires an explicit cavity")
        before = model.full_fit
        old_contacts = before["areas"].copy()
        body_water = model.body_water.copy()
        body_sites = model.body_sites.copy()
        nudge_start = model.surface_nudges
        mothers = np.asarray([addresses.index(a) for a in batch])
        second = count + np.arange(len(batch))
        native_separation = None
        warm = None
        split, solve = lc.split, model.solve_all

        def place(split_plan, split_addresses, split_batch, generators, *args, **kwargs):
            nonlocal warm, native_separation
            result = split(split_plan, split_addresses, split_batch, generators, *args, **kwargs)
            placed = result[1]
            native_separation = np.linalg.norm(placed[second + bodies] - placed[mothers], axis=1)
            if arm == "local":
                shifted, warm = local_birth_sites(placed, generators, mothers, count, bodies, before)
                result = (result[0], shifted, *result[2:])
            return result

        def solve_birth(generators, lens_water, bounds, guess=None):
            nonlocal warm
            if warm is not None:
                guess, warm = warm, None
            return solve(generators, lens_water, bounds, guess)

        with patch.object(lc, "split", place), patch.object(model, "solve_all", solve_birth):
            out = native_divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals,
                                offsets, fluid)
        if native_separation is None or warm is not None:
            raise RuntimeError("The native split and first fit must each run once")
        retained = np.setdiff1d(np.arange(count), mothers)
        if not np.array_equal(out[1][retained], sites[retained]):
            raise ValueError("The split displaced an undivided generator")
        np.testing.assert_array_equal(model.body_water, body_water)
        np.testing.assert_allclose(out[2][mothers] + out[2][second], vols[mothers], rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(out[3][mothers] + out[3][second], amounts[mothers], rtol=1e-12, atol=1e-12)
        ratio = np.linalg.norm(out[1][second] - out[1][mothers], axis=1) / native_separation
        np.testing.assert_allclose(ratio, LOCAL_SCALE if arm == "local" else 1., rtol=1e-10, atol=1e-12)
        log.append(dict(t=t, mothers=list(batch),
                        **contact_changes(old_contacts, model.full_fit["areas"], mothers, count, bodies),
                        nudge_count=model.surface_nudges - nudge_start,
                        cavity_site_shift=float(np.linalg.norm(model.body_sites - body_sites)),
                        volume_error=float(model.full_fit["rel_vol_err"]),
                        pump_water_pl=float((body_water.sum() + fluid[:, 0].sum()) * model.water_pl),
                        daughter_separation_over_native=ratio.tolist(),
                        daughter_polarity=np.column_stack((out[5][mothers], out[5][second])).tolist()))
        return out

    return patch.object(model, "divide", divide)


def simulate(seed, dt, arm, device, out, payload):
    model = replay.build(seed, dt, device, out / f"{seed}-{dt:g}-{arm}.progress.json")
    state = replay.restore(model, payload)
    schedule = lc.division_schedule

    def delay(seed, rounds):
        plan, events = schedule(seed, rounds)
        return plan, {(t + DELAY if t in CUTS else t): batch for t, batch in events.items()}

    events = []
    with patch.object(lc, "division_schedule", delay if arm == "no_cut" else schedule), instrument_division(model, arm, events):
        result = replay.simulate(model, dt, restart=state)
    expected_times = tuple(t + DELAY if arm == "no_cut" else t for t in CUTS)
    if tuple(e["t"] for e in events) != expected_times:
        raise ValueError(f"Wrong cleavage schedule for {arm}")
    return dict(result, birth_contacts=events)


def audit_reference(current, saved):
    result = replay.compare(saved, current)
    result["passes"] = (current["solver"] and all(result["cuts_equal"]) and
                        not any(result["mismatch_frames"].values()) and
                        result["water_max_pl"] <= 1e-6 and result["area_max_um2"] <= 1e-4)
    return result


def run(seed, device, out):
    import torch

    torch.set_num_threads(1)
    out.mkdir(parents=True, exist_ok=True)
    reference = json.loads((replay.OUT / f"{seed}.json").read_text())
    payload = (replay.OUT / f"{seed}-t9.5.checkpoint.pkl").read_bytes()
    digest = sha256(payload).hexdigest()
    if not reference["restart_qualified"] or digest != reference["checkpoint_sha256"]:
        raise ValueError("The checkpoint must be the verified saved state from the previous replay")
    for dt, suffix, saved in ((replay.NATIVE, "", "sham"), (replay.FINE, f"-dt{replay.FINE:g}", "fine")):
        file = out / f"{seed}{suffix}.json"
        if file.exists():
            raise FileExistsError(file)
        print(f"{seed} {dt:g} native replay", flush=True)
        native = simulate(seed, dt, "native", device, out, payload)
        audit = audit_reference(native, reference[saved])
        if not audit["passes"]:
            raise RuntimeError(f"The native replay drifted: {audit}")
        arms = {"native": native}
        for arm in ARMS[1:]:
            print(f"{seed} {dt:g} {arm}", flush=True)
            arms[arm] = simulate(seed, dt, arm, device, out, payload)
        write(file, dict(seed=seed, dt=dt, checkpoint_sha256=digest, native_audit=audit, arms=arms))
        print(f"{seed} {dt:g} complete", flush=True)
        if not all(a["solver"] for a in arms.values()):
            raise RuntimeError("A branch failed the solver checks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, choices=(1313, 1314), required=True)
    parser.add_argument("--device", default="cuda:0")
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    run(args.seed, args.device, args.out)
