"""Read-only comparison of separatrix proximity against the primary scores."""
import argparse
import hashlib
import json
from pathlib import Path

from . import fresh_depletion_saddle_holdout as primary


CAMPAIGN = primary.OUT.with_name('fresh-depletion-matched-schedule-v1')
PRIMARY_SHA256 = '5ab0900929839fd6020aa54a55908c83d508de0af9bebdcd1546b1b764b3a164'
FIELDS = ('proximity', 'saddle_score', 'marker_score', 'ligand_score')


def evaluate(runs, frozen):
    groups = []
    for result in runs:
        forecasts = frozen[str(result['history'])]['scores'][f"{result['dt']:g}"]
        for row, forecast in zip(result['rows'], forecasts, strict=True):
            if any(row[k]!=forecast[k] for k in ('cue','lineage','arm')):
                raise ValueError('Depletion and forecast identifiers disagree')
            group = []
            for cell, locked in zip(row['candidates'], forecast['cells'], strict=True):
                if any(cell[k]!=locked[k] for k in ('mother','saddle_score')):
                    raise ValueError('Completed comparison differs from the frozen forecast')
                distance = locked['saddle_score']
                group.append(dict(cell, proximity=None if distance is None else -abs(distance)))
            groups.append(group)
    shared = [[cell for cell in group if cell['proximity'] is not None] for group in groups]
    candidates = [cell for group in groups for cell in group]
    matched = [cell for group in shared for cell in group]
    return dict(interventions=len(groups), candidates=len(candidates),
                recruits=sum(cell['recruited'] for cell in candidates),
                shared_candidates=len(matched), shared_recruits=sum(cell['recruited'] for cell in matched),
                within_depletion=primary.rank(shared,FIELDS), pooled=primary.rank([matched],FIELDS))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', type=Path, default=CAMPAIGN)
    args = parser.parse_args()
    registration = (args.campaign/'registration.json').read_bytes()
    if hashlib.sha256(registration).hexdigest()!=PRIMARY_SHA256:
        raise ValueError('This secondary analysis is registered only for the locked 1304–1306 campaign')
    manifest = json.loads(registration)
    source = json.loads((args.campaign/'comparison.json').read_text())
    forecast = (args.campaign/'predictions-before-depletion.json').read_bytes()
    digest = hashlib.sha256(forecast).hexdigest()
    if source['predictions_sha256']!=digest:
        raise ValueError('Frozen candidate scores changed')
    frozen = json.loads(forecast)
    steps = manifest['chemistry_steps']
    expected = {(history,dt) for history in manifest['histories'] for dt in steps}
    observed = [(r['history'],r['dt']) for r in source['runs']]
    if set(observed)!=expected or len(observed)!=len(expected):
        raise ValueError('Both chemistry steps are required for every registered history')
    by_step = {f'{dt:g}':evaluate([r for r in source['runs'] if r['dt']==dt],frozen) for dt in steps}
    print(json.dumps(dict(primary_registration_sha256=PRIMARY_SHA256, forecasts_sha256=digest,
                         timestep_disagreements=source['timestep_disagreements'], results=by_step),
                     indent=2, allow_nan=False))


if __name__=='__main__':
    main()
