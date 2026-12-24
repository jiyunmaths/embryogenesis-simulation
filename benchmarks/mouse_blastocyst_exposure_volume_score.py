"""Score sustained exterior exposure of original inner lineages."""

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path


NATIVE_OUTSIDE_CUTOFF = 1e-7
AREA_THRESHOLDS_UM2 = {"native": NATIVE_OUTSIDE_CUTOFF, "primary": 1.0, "large": 10.0}
MIN_DURATION = 1.0
TIME_TOLERANCE = 1e-9


@dataclass
class ExposureEpisode:
    address: str
    first_index: int
    onset_stage: str
    initially_exposed: bool
    last_index: int
    peak_area: float


def outside_areas(row):
    if len(set(row["addresses"])) != len(row["addresses"]):
        raise ValueError(f"Duplicate cell address at t={row['t']}")
    areas = dict(zip(row["addresses"], map(float, row["outside_area"]), strict=True))
    if any(area < 0 or not math.isfinite(area) for area in areas.values()):
        raise ValueError(f"Invalid exterior face area at t={row['t']}")
    return areas


def cavity_volume(row):
    geometry = row["geometry"]
    volume = (float(geometry["dominant_body_pl"]) if "dominant_body_pl" in geometry
              else float(geometry["water_pl"]) * float(geometry["share"]))
    if not math.isfinite(volume) or volume < 0:
        raise ValueError(f"Invalid dominant cavity volume at t={row['t']}")
    return volume


def stage_of_onset(index, address, previous, cut, exposed):
    if index == 0:
        return "checkpoint"
    if cut is not None:
        if exposed(cut[address]):
            return "immediately_after_cleavage_refit"
        return "after_cleavage_refit"
    if address not in previous:
        return "birth_without_refit_readout"
    return "between_saved_frames"


def score_threshold(frames, times, volumes, areas, cuts, founders, name, area, minimum_duration):
    def exposed(value):
        return value > area if name == "native" else value >= area

    active = {}
    episodes = []
    for index, current in enumerate(areas):
        previous = {} if index == 0 else areas[index - 1]
        cut = None if index == 0 else cuts.get(times[index - 1])
        following = {}
        for address, surface in current.items():
            if address[:5] not in founders or not exposed(surface):
                continue
            previous_episode = active.get(address)
            if cut is not None and not exposed(cut[address]):
                previous_episode = None
            if previous_episode is None:
                mother = active.get(address[:-1])
                # A daughter continuing a left-censored maternal exposure stays
                # left-censored. An observed covered refit breaks that chain.
                inherited = (mother is not None and mother.initially_exposed
                             and (cut is None or exposed(cut[address])))
                onset_stage = stage_of_onset(index, address, previous, cut, exposed)
                previous_episode = ExposureEpisode(address, index, onset_stage,
                                                   index == 0 or inherited, index, surface)
                episodes.append(previous_episode)
            previous_episode.last_index = index
            previous_episode.peak_area = max(previous_episode.peak_area, surface)
            following[address] = previous_episode
        active = following

    events = []
    for episode in episodes:
        i, j = episode.first_index, episode.last_index
        onset_t, end_t = times[i], times[j]
        # Duration is computed in model time and does not depend on step count.
        duration = end_t - onset_t
        sustained = duration + TIME_TOLERANCE >= minimum_duration
        cutoff = onset_t + minimum_duration
        confirmation = next((k for k in range(i, j + 1)
                             if times[k] + TIME_TOLERANCE >= cutoff), None)
        events.append(dict(
            founder=episode.address[:5], address=episode.address, onset_stage=episode.onset_stage,
            present_at_checkpoint_or_continued_from_mother=episode.initially_exposed,
            last_prior_t=None if i == 0 else times[i - 1], onset_t=onset_t,
            last_prior_volume_pl=None if i == 0 else volumes[i - 1], onset_volume_pl=volumes[i],
            onset_cell_count=len(frames[i]["addresses"]),
            last_observed_exposed_t=end_t, sample_duration=duration,
            peak_exterior_area_um2=episode.peak_area, sustained=sustained,
            confirmed_t=None if confirmation is None else times[confirmation],
            confirmed_volume_pl=None if confirmation is None else volumes[confirmation],
            present_at_endpoint=j == len(times) - 1,
            right_censored_without_confirmation=j == len(times) - 1 and not sustained))

    events.sort(key=lambda event: (event["onset_t"], event["address"]))
    first_new = {}
    first_any = {}
    for event in events:
        if event["sustained"]:
            first_any.setdefault(event["founder"], event)
            if not event["present_at_checkpoint_or_continued_from_mother"]:
                first_new.setdefault(event["founder"], event)

    def census(index, include_addresses=False):
        census_areas = {a: value for a, value in areas[index].items() if a[:5] in founders}
        exterior = sorted(a for a, value in census_areas.items() if exposed(value))
        exterior_families = {a[:5] for a in exterior}
        record = dict(t=times[index], cavity_volume_pl=volumes[index],
                      cell_count=len(areas[index]), original_descendants=len(census_areas),
                      exposed_descendants=len(exterior),
                      num_exposed_families=len(exterior_families))
        if include_addresses:
            record.update(exposed_addresses=exterior, exposed_families=sorted(exterior_families),
                          fully_covered_families=sorted(founders - exterior_families))
        return record

    initial, endpoint = census(0, include_addresses=True), census(-1, include_addresses=True)
    persistent_endpoint = [event for event in events if event["sustained"]
                           and event["present_at_endpoint"]]
    right_censored = [event for event in events if event["right_censored_without_confirmation"]]
    return dict(area_um2=area, strict_inequality=name == "native",
                start=initial, endpoint=endpoint,
                num_families_any_sustained=len(first_any),
                num_families_new_sustained=len(first_new),
                first_any_by_family=first_any, first_new_by_family=first_new,
                earliest_new=min(first_new.values(), key=lambda row: (row["onset_t"], row["address"]),
                                 default=None),
                initially_fully_covered_families_newly_exposed=sorted(
                    set(initial["fully_covered_families"]) & first_new.keys()),
                no_new_sustained_episode_observed=sorted(founders - first_new.keys()),
                endpoint_sustained_descendants=len(persistent_endpoint),
                endpoint_sustained_addresses=sorted(e["address"] for e in persistent_endpoint),
                endpoint_sustained_families=sorted({e["founder"] for e in persistent_endpoint}),
                right_censored_without_confirmation_addresses=sorted(
                    e["address"] for e in right_censored),
                saved_series=[census(i) for i in range(len(times))],
                episodes=events)


def score_run(run, founders=None, *, min_duration=MIN_DURATION):
    """Score three area thresholds from saved 64→128-cell frames and optional cuts.

    The first frame is the common 64-cell checkpoint. The 32-cell founder
    addresses in `founders` identify families independently of current labels.
    Cut records use the time at the left edge of the step and the exterior
    areas immediately after the division refit. Supply the converted solver
    cutoff in `native_outside_area_um2` when its areas use model units.
    """
    if not math.isfinite(min_duration) or min_duration <= 0:
        raise ValueError("Exposure duration must be positive and finite")
    frames = run["frames"]
    founders = set(run["founders"] if founders is None else founders)
    if not founders or any(len(a) != 5 for a in founders):
        raise ValueError("Expected the original 32-cell inner founder addresses")
    times = [float(row["t"]) for row in frames]
    if (len(times) < 2 or any(not math.isfinite(t) for t in times)
            or any(right <= left for left, right in zip(times, times[1:]))):
        raise ValueError("Expected at least two frames at strictly increasing finite times")
    areas = [outside_areas(row) for row in frames]
    if len(areas[0]) != 64:
        raise ValueError("The first frame must be the 64-cell checkpoint")
    if any(not founders <= {a[:5] for a in sample} for sample in areas):
        raise ValueError("An original inner lineage is absent from a saved frame")
    volumes = [cavity_volume(row) for row in frames]
    cuts = {}
    kept_times = dict(zip(times[:-1], areas[1:], strict=True))
    for row in run.get("cut_geometry", ()):
        t = float(row["t"])
        cut = outside_areas(row)
        if t in cuts or t not in kept_times or cut.keys() != kept_times[t].keys():
            raise ValueError(f"Immediate cut readout at t={t} does not align with one saved step")
        cuts[t] = cut
    native_cutoff = float(run.get("native_outside_area_um2", NATIVE_OUTSIDE_CUTOFF))
    if not math.isfinite(native_cutoff) or native_cutoff <= 0:
        raise ValueError("The native exposure cutoff must be positive and finite")
    thresholds = dict(AREA_THRESHOLDS_UM2, native=native_cutoff)
    return dict(
        founders=sorted(founders), min_duration=min_duration, observations=len(frames),
        cuts_observed=len(cuts),
        scores={name: score_threshold(frames, times, volumes, areas, cuts, founders,
                                      name, threshold, min_duration)
                for name, threshold in thresholds.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path, nargs="+")
    args = parser.parse_args()
    scored = {str(path): score_run(json.loads(path.read_text())) for path in args.result}
    print(json.dumps(scored[str(args.result[0])] if len(scored) == 1 else scored,
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
