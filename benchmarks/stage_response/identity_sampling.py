"""Exact nested-sampling diagnostics for the existing ordinal observation.

Embryos, never cells, are relabelled or removed. This estimates no imaging
noise and does not unlock empirical circuit scoring.
"""
import argparse
from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import shutil
import time

import identity_observation as observation


REPO = Path(__file__).resolve().parents[2]
PROTOCOL = REPO/'docs/identity_sampling_protocol.json'


def record(value):
    return observation.exact_record(value)


def cross_mean(matrix, treated, controls):
    observation.require(bool(treated) and bool(controls), 'Both embryo arms required')
    return sum((matrix[i][j] for i in treated for j in controls), Fraction(0))/(len(treated)*len(controls))


def exact_product_tail(groups, observed):
    """Inclusive tail of a sum, with exact integer meet-in-the-middle counts."""
    observation.require(bool(groups) and all(groups), 'Nonempty null groups required')
    denominator = math.lcm(observed.denominator, *(x.denominator for g in groups for x in g))
    integers = [[x.numerator*(denominator//x.denominator) for x in g] for g in groups]
    threshold = observed.numerator*(denominator//observed.denominator)
    split = len(groups)//2
    left = [sum(values) for values in itertools.product(*integers[:split])]
    right = sorted(sum(values) for values in itertools.product(*integers[split:]))
    count = sum(len(right)-bisect_left(right, threshold-x) for x in left)
    return dict(probability=record(Fraction(count, len(left)*len(right))),
                inclusive_tail_assignments=count, total_assignments=len(left)*len(right))


def sign_reversal(values):
    centered = [x-Fraction(1,2) for x in values]
    observed = sum(centered, Fraction(0))
    draws = [sum((s*x for s,x in zip(signs,centered)),Fraction(0))
             for signs in itertools.product((-1,1), repeat=len(values))]
    return dict(assignments=len(draws),
        one_sided=record(Fraction(sum(x >= observed for x in draws),len(draws))),
        two_sided=record(Fraction(sum(abs(x) >= abs(observed) for x in draws),len(draws))))


def prepare_litter(rows, cfg, representation, budget):
    embryos = defaultdict(list)
    for row in rows:
        embryos[row['Embryo_ID']].append(row)
    names = sorted(embryos)
    treated = [i for i,n in enumerate(names) if embryos[n][0]['Treatment'] == 'PD03_1']
    controls = [i for i in range(len(names)) if i not in treated]
    observation.require(bool(treated) and bool(controls), 'Missing original arm')
    observation.require(math.comb(len(names),len(treated)) <= budget, 'Assignment budget exceeded')
    matrices = {}
    for marker,orientation in (('N',1),('G',-1)):
        channel = cfg['observable'][marker][representation]
        values = [[float(r[channel]) for r in embryos[n]] for n in names]
        matrices[marker] = [[observation.superiority(x,y,orientation) for y in values] for x in values]
    assignments = []
    for selected in itertools.combinations(range(len(names)),len(treated)):
        remaining = [i for i in range(len(names)) if i not in selected]
        assignments.append(dict(treated=[names[i] for i in selected], probabilities={
            m:record(cross_mean(matrix, selected, remaining)) for m,matrix in matrices.items()}))
    original = {m:cross_mean(matrix,treated,controls) for m,matrix in matrices.items()}
    deletions = []
    for index,name in enumerate(names):
        t,c=[i for i in treated if i != index],[i for i in controls if i != index]
        deletions.append(dict(removed=name, arm=embryos[name][0]['Treatment'],
            available=bool(t and c), probabilities={m:record(cross_mean(matrix,t,c)) for m,matrix in matrices.items()}
            if t and c else None))
    return dict(embryos=names, control_count=len(controls), treated_count=len(treated),
        original={m:record(x) for m,x in original.items()}, assignments=assignments, deletions=deletions)


def fraction(item):
    return Fraction(item['numerator'],item['denominator'])


def bounds(values):
    return [min(values),max(values)] if values else None


def analyze(rows, observation_cfg, representation, cfg):
    groups = defaultdict(list)
    for row in rows:
        groups[row['Experiment']].append(row)
    observation.require(0 < len(groups) <= cfg['execution']['maximum_litters'], 'Litter budget exceeded')
    litters = {e:prepare_litter(r,observation_cfg,representation,
        cfg['execution']['maximum_assignments_per_litter']) for e,r in sorted(groups.items())}
    total = math.prod(len(g['assignments']) for g in litters.values())
    observation.require(total <= cfg['execution']['maximum_global_assignments'], 'Global permutation budget exceeded')
    scores = {}
    for marker in ('N','G'):
        values = [fraction(g['original'][marker]) for g in litters.values()]
        summed = sum(values,Fraction(0))
        null_groups = [[fraction(a['probabilities'][marker]) for a in g['assignments']] for g in litters.values()]
        # A symmetry check on the full assignment distribution, not a presumed
        # biological measurement-noise model.
        observation.require(all(sum(g,Fraction(0))/len(g) == Fraction(1,2) for g in null_groups), 'Incorrect permutation centering')
        scores[marker] = dict(original_equal_litter_mean=record(summed/len(litters)),
            embryo_label_tail=exact_product_tail(null_groups,summed),
            litter_sign_reversal=sign_reversal(values))
    deletions = []
    for experiment,g in litters.items():
        for d in g['deletions']:
            row = dict(experiment=experiment, **d)
            if d['available']:
                row['equal_litter_mean'] = {m:record((sum((fraction(other['original'][m]) for e,other in litters.items()
                    if e != experiment),Fraction(0))+fraction(d['probabilities'][m]))/len(litters)) for m in ('N','G')}
            deletions.append(row)
    observation.require(len(deletions) <= cfg['execution']['maximum_embryo_deletions_per_representation'], 'Deletion budget exceeded')
    return dict(litters=litters, scores=scores, embryo_deletions=deletions,
        deletion_summary={m:dict(available=sum(d['available'] for d in deletions),
            unavailable=sum(not d['available'] for d in deletions),
            litter_nonpositive=[d['removed'] for d in deletions if d['available'] and fraction(d['probabilities'][m]) <= Fraction(1,2)],
            overall_nonpositive=[d['removed'] for d in deletions if d['available'] and fraction(d['equal_litter_mean'][m]) <= Fraction(1,2)],
            litter_range=bounds([d['probabilities'][m]['value'] for d in deletions if d['available']]),
            overall_range=bounds([d['equal_litter_mean'][m]['value'] for d in deletions if d['available']])) for m in ('N','G')})


def run(output):
    started = time.perf_counter()
    cfg = observation.read(PROTOCOL)
    observation.require(cfg['version']=='identity-sampling-v1', 'Wrong protocol')
    observation.require(cfg['execution']['new_integrations']==0 and cfg['execution']['fits']==0, 'No dynamics/fits allowed')
    parent=Path(cfg['parent_root']); output=Path(output)
    observation.require(not output.exists(), 'Preserve existing output')
    original = observation.read(parent/'registration.json')
    copies={}
    for index,(name,expected) in enumerate(original['sources_sha256'].items()):
        snapshot=parent/'source'/f'{index:02d}-{Path(name).name}'
        observation.require(observation.digest(snapshot)==expected,'Changed parent snapshot')
        copies[Path(name).name]=snapshot
    data=copies['calibration_cells.json']; obs_cfg=observation.read(copies['identity_observation_protocol.json'])
    observation.require(observation.digest(data)==cfg['input_sha256'],'Changed input')
    observation.require(observation.digest(parent/'result.json')==cfg['parent_result_sha256'],'Changed parent result')
    observation.require(observation.read(parent/'independent_audit.json')['passed'],'Parent audit failed')
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'tests/test_identity_sampling.py',
           Path(observation.__file__).resolve(),parent/'result.json',parent/'registration.json',
           parent/'independent_audit.json',copies['identity_observation_protocol.json'],data]
    pins={str(p):observation.digest(p) for p in paths}
    output.mkdir(parents=True); (output/'source').mkdir()
    for i,p in enumerate(paths): shutil.copyfile(p,output/'source'/f'{i:02d}-{p.name}')
    observation.write_new(output/'registration.json',dict(protocol=cfg,sources_sha256=pins,
        new_circuit_scoring=False, prior_exposure=cfg['prior_exposure']))
    rows,unique=observation.validate_rows(observation.read(data),obs_cfg)
    results={name:analyze(rr,obs_cfg,kind,cfg) for name,rr,kind in (
        ('primary_corrected',rows,'corrected'),('raw_sensitivity',rows,'raw'),
        ('deduplicated_corrected',unique,'corrected'),('deduplicated_raw',unique,'raw'))}
    observation.require(all(observation.digest(p)==pins[str(p)] for p in paths),'Source changed during analysis')
    result=dict(complete=True,analyses=results,experimental_litters=4,endpoint_embryos=26,
        comparison_status='blocked_observation_and_initialization',new_integrations=0,fits=0,
        technical_noise_estimated=False,late_outcomes_opened=False,reserved_reporter_outcomes_opened=False,
        random_assignment_verified=False,elapsed_seconds=time.perf_counter()-started)
    observation.write_new(output/'result.json',result)
    observation.write_new(output/'completion.json',dict(result_sha256=observation.digest(output/'result.json'),
        registration_sha256=observation.digest(output/'registration.json')))
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--execute',action='store_true')
    args=parser.parse_args()
    observation.require(args.execute,'Read protocol and pass --execute')
    result=run(args.output)
    print(json.dumps(dict(complete=result['complete'],comparison_status=result['comparison_status'],
        elapsed_seconds=result['elapsed_seconds'],output=str(args.output)),indent=2))
