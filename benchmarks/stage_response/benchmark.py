"""One retrospective embryo-level benchmark; no production model changes."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
PROTOCOL = HERE / 'protocol.json'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write_new(path, value):
    """Reruns may reproduce an artifact, never overwrite different evidence."""
    path = Path(path)
    text = json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + '\n'
    if path.exists() and path.read_text() != text:
        raise ValueError(f'Preserve existing evidence: {path}')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def load_source(config):
    source = Path(config['root']) / 'source'
    manifest = read(source / 'manifest.json')
    if manifest['commit'] != config['source_commit']:
        raise ValueError('Unexpected source version')
    for item in manifest['files']:
        if digest(source / item['name']) != item['sha256']:
            raise ValueError('Source hash changed: ' + item['name'])
    if digest(source / 'FGF_all_pooled_trans.csv') != config['source_sha256']:
        raise ValueError('Unexpected measurements')
    with (source / 'FGF_all_pooled_trans.csv').open(newline='') as f:
        rows = list(csv.DictReader(f))
    with (source / 'FGFonCD1_exp_ref.csv').open(newline='') as f:
        references = list(csv.DictReader(f))
    return rows, references


def select(rows, references, config):
    """Choose by metadata only. No class or fluorescence enters selection."""
    dates = defaultdict(set)
    for r in references:
        dates[r['Experiment']].add(r['Exp_date'])
    metadata = {}
    columns = ('Experiment', 'Regime', 'Treatment', 'Tt_length', 'Xpoint', 'Markers')
    for r in rows:
        item = {k: r[k] for k in columns}
        key = r['Embryo_ID']
        if key in metadata and metadata[key] != item:
            raise ValueError('Inconsistent embryo metadata: ' + key)
        metadata[key] = item
    groups = defaultdict(lambda: defaultdict(list))
    wanted = config['calibration_regimes'] + config['evaluation_regimes']
    for key, r in metadata.items():
        if (r['Regime'] in wanted and r['Markers'] == config['marker_panel']
                and r['Xpoint'] == config['endpoint']
                and r['Treatment'] in (config['control'], config['intervention'])):
            if len(dates[r['Experiment']]) != 1:
                raise ValueError('Ambiguous collection date')
            groups[(r['Regime'], r['Experiment'])][r['Treatment']].append(key)
    paired = {key: value for key, value in groups.items() if len(value) == 2}
    evaluation = {exp for (regime, exp) in paired if regime in config['evaluation_regimes']}
    evaluation_dates = {next(iter(dates[e])) for e in evaluation}
    calibration = {exp for (regime, exp) in paired
                   if regime in config['calibration_regimes']
                   and next(iter(dates[exp])) not in evaluation_dates}
    if calibration & evaluation:
        raise ValueError('Litter leakage')
    excluded = []
    for (regime, exp), arms in sorted(groups.items()):
        reason = ('missing_matched_arm' if len(arms) != 2 else
                  'shared_evaluation_collection_date' if exp not in calibration | evaluation else None)
        if reason:
            excluded.append(dict(Experiment=exp, Regime=regime, reason=reason))
    records = []
    for (regime, exp), arms in sorted(paired.items()):
        if exp not in calibration | evaluation:
            continue
        for ids in arms.values():
            for key in ids:
                r = metadata[key]
                duration = r['Tt_length']
                if not duration.endswith('h') or not float(duration[:-1]) > 0:
                    raise ValueError('Missing actual exposure duration')
                records.append(dict(Embryo_ID=key, **r, exposure_hours=float(duration[:-1]),
                    collection_date=next(iter(dates[exp])),
                    split='calibration' if exp in calibration else 'evaluation'))
    for regime in wanted:
        if not any(r['Regime'] == regime for r in records):
            raise ValueError('No eligible litters for ' + regime)
    return sorted(records, key=lambda r: r['Embryo_ID']), excluded, calibration


def embryo_fractions(rows, ids):
    """Never pool cells across embryos or discard intermediate classes."""
    ids = set(ids)
    groups = defaultdict(list)
    for row in rows:
        if row['Embryo_ID'] in ids and row['TE_ICM'] == 'ICM':
            groups[row['Embryo_ID']].append(row)
    if set(groups) != ids:
        raise ValueError('Missing ICM cells')
    result = {}
    for key, cells in groups.items():
        by_id = {}
        duplicate_rows = 0
        for r in cells:
            if r['Cell_ID'] in by_id:
                if by_id[r['Cell_ID']] != r:
                    raise ValueError('Conflicting duplicate segmented cell')
                duplicate_rows += 1
            by_id[r['Cell_ID']] = r
        counts = Counter(r['Identity.km'] for r in cells)
        if set(counts) - {'EPI', 'PRE', 'DP', 'DN'}:
            raise ValueError('Missing or invalid author ICM class; no manual fallback')
        unique = Counter(r['Identity.km'] for r in by_id.values())
        result[key] = dict(icm_source_rows=len(cells), counts=dict(counts),
            exact_duplicate_rows=duplicate_rows, unique_cell_ids=len(by_id),
            p_epi=counts['EPI']/len(cells), p_epi_unique=unique['EPI']/len(by_id))
    return result


def prepare(config):
    rows, refs = load_source(config)
    records, excluded, calibration = select(rows, refs, config)
    ids = {r['Embryo_ID'] for r in records if r['split'] == 'calibration'}
    # Additional untreated starting samples stay inside calibration litters.
    starting = {r['Embryo_ID'] for r in rows if r['Experiment'] in calibration
                and r['Treatment'] == 'Littermate' and r['Xpoint'] == 'sp'
                and r['Markers'] == config['marker_panel']}
    fractions = embryo_fractions(rows, ids | starting)
    out = Path(config['root']) / 'prepared'
    write_new(out / 'calibration_embryos.json', fractions)
    write_new(out / 'calibration_cells.json', [r for r in rows if r['Embryo_ID'] in ids | starting])
    # No held-out class counts or fluorescence are copied into this manifest.
    write_new(out / 'split.json', dict(records=records, excluded=excluded,
                                     calibration_starting_embryos=sorted(starting)))
    inventory = []
    for split, regimes in [('calibration', config['calibration_regimes']), ('evaluation', config['evaluation_regimes'])]:
        for regime in regimes:
            group = [r for r in records if r['split'] == split and r['Regime'] == regime]
            inventory.append(dict(split=split, regime=regime, embryos=len(group),
                litters=len({r['Experiment'] for r in group}),
                collection_dates=len({r['collection_date'] for r in group}),
                treatments=dict(Counter(r['Treatment'] for r in group))))
    summary = dict(protocol_sha256=digest(PROTOCOL), source_sha256=config['source_sha256'],
        inventory=inventory, excluded=excluded, starting_embryos=len(starting),
        evaluation_outcomes_opened=False,
        calibration_duplicate_rows=sum(v['exact_duplicate_rows'] for v in fractions.values()),
        calibration_max_deduplication_effect=max(abs(v['p_epi']-v['p_epi_unique']) for v in fractions.values()),
        artifacts={p.name: digest(p) for p in sorted(out.glob('*.json')) if p.name != 'preparation.json'})
    write_new(out / 'preparation.json', summary)
    return summary


def effects(records, values, control, intervention):
    groups = defaultdict(lambda: defaultdict(list))
    for r in records:
        groups[(r['Regime'], r['Experiment'], r['collection_date'])][r['Treatment']].append(values[r['Embryo_ID']])
    result = []
    for (regime, experiment, date), arms in sorted(groups.items()):
        if set(arms) != {control, intervention}:
            raise ValueError('Unpaired effect')
        c, d = float(np.mean(arms[control])), float(np.mean(arms[intervention]))
        result.append(dict(regime=regime, experiment=experiment, date=date, control=c, treated=d, effect=d-c))
    return result


def bootstrap_discrepancy(rows, key, count, seed):
    """Resample clusters; within-cluster embryos/arms remain together."""
    groups = defaultdict(list)
    for r in rows:
        groups[r[key]].append(r['error'])
    units = list(groups.values())
    rng = np.random.default_rng(seed)
    samples = []
    for indices in rng.integers(0, len(units), size=(count, len(units))):
        samples.append(np.mean([v for i in indices for v in units[i]]))
    return np.quantile(samples, [.025, .975]).tolist()


def score(config, prediction_path):
    prediction = read(prediction_path)
    root = Path(config['root']); prep = read(root/'prepared/preparation.json')
    if prediction['protocol_sha256'] != digest(PROTOCOL) or prep['protocol_sha256'] != digest(PROTOCOL):
        raise ValueError('Changed protocol')
    if prediction['source_sha256'] != config['source_sha256']:
        raise ValueError('Changed data version')
    for name, expected in prep['artifacts'].items():
        if digest(root/'prepared'/name) != expected:
            raise ValueError('Changed prepared artifact')
    # Fit evidence must exist before loading any experimental response outcomes.
    for item in prediction['frozen_model_files']:
        if digest(item['path']) != item['sha256']:
            raise ValueError('Changed fitted model artifact')
    if not prediction['frozen_model_files'] or not prediction['calibration_passed']:
        raise ValueError('A frozen, calibration-qualified candidate is required')
    records = read(root/'prepared/split.json')['records']
    evaluation = [r for r in records if r['split'] == 'evaluation']
    entries = prediction['predictions']
    predicted = {r['Embryo_ID']: float(r['p_epi']) for r in entries}
    if len(predicted) != len(entries) or set(predicted) != {r['Embryo_ID'] for r in evaluation}:
        raise ValueError('Exactly one prediction for each held-out embryo required')
    if not all(np.isfinite(v) and 0 <= v <= 1 for v in predicted.values()):
        raise ValueError('Invalid predicted fraction')
    destination = root/'evaluation'/digest(prediction_path)
    write_new(destination/'prediction_lock.json', prediction)
    rows, _ = load_source(config)
    measured = embryo_fractions(rows, predicted)
    observed = effects(evaluation, {k:v['p_epi'] for k,v in measured.items()}, config['control'], config['intervention'])
    estimated = effects(evaluation, predicted, config['control'], config['intervention'])
    training = read(root/'prepared/calibration_embryos.json')
    early = effects([r for r in records if r['split']=='calibration'],
                    {k:v['p_epi'] for k,v in training.items()},config['control'],config['intervention'])
    constant = float(np.mean([r['effect'] for r in early if r['regime']==config['calibration_regimes'][-1]]))
    # Stage and exposure length covary: compare with a duration-only baseline.
    hours = {e: float(np.mean([r['exposure_hours'] for r in records if r['Experiment']==e]))
             for e in {r['Experiment'] for r in records}}
    x = np.array([[1., hours[r['experiment']]] for r in early])
    duration_fit = np.linalg.lstsq(x, [r['effect'] for r in early], rcond=None)[0]
    comparisons = [dict(**o, predicted=p['effect'], error=p['effect']-o['effect'],
                        predicted_control=p['control'],predicted_treated=p['treated'])
                   for o,p in zip(observed,estimated)]
    summaries = []
    for regime in config['evaluation_regimes']:
        r = [v for v in comparisons if v['regime']==regime]
        mean = lambda key: float(np.mean([v[key] for v in r]))
        error = mean('error'); arm_errors=[mean('predicted_control')-mean('control'),mean('predicted_treated')-mean('treated')]
        intervals={key:bootstrap_discrepancy(r,key,config['bootstrap_replicates'],config['bootstrap_seed']) for key in ['experiment','date']}
        summaries.append(dict(regime=regime,observed_effect=mean('effect'),predicted_effect=mean('predicted'),
            error=error,arm_errors=arm_errors,intervals=intervals,
            point_accuracy_passed=max(abs(error),*map(abs,arm_errors))<=config['equivalence_margin'],
            uncertainty_within_margin={key:max(map(abs,ci))<=config['equivalence_margin'] for key,ci in intervals.items()},
            zero_effect_error=abs(mean('effect')),constant_effect_error=abs(constant-mean('effect')),
            duration_effect_error=abs(float(np.mean([np.clip(duration_fit@[1.,hours[v['experiment']]],-1.,1.) for v in r]))-mean('effect'))))
    mae=float(np.mean([abs(r['error']) for r in summaries]))
    unique_observed = effects(evaluation, {k:v['p_epi_unique'] for k,v in measured.items()}, config['control'], config['intervention'])
    unique_early = effects([r for r in records if r['split']=='calibration'],
        {k:v['p_epi_unique'] for k,v in training.items()}, config['control'], config['intervention'])
    result=dict(prediction_sha256=digest(prediction_path),comparisons=comparisons,summaries=summaries,
        duplicate_sensitivity=dict(evaluation_effects=unique_observed,
            calibration_effects=unique_early,
            calibration_constant_baseline=float(np.mean([r['effect'] for r in unique_early if r['regime']==config['calibration_regimes'][-1]])),
            evaluation_duplicate_rows=sum(v['exact_duplicate_rows'] for v in measured.values())),
        mean_absolute_effect_error=mae,constant_baseline_effect=constant,
        duration_baseline_coefficients=duration_fit.tolist(),
        beats_all_baselines=all(np.mean([r[key] for r in summaries])-mae>=config['baseline_improvement_margin'] for key in ['zero_effect_error','constant_effect_error','duration_effect_error']),
        caveat='Retrospective small-cohort benchmark, not prospective or whole-embryo validation.')
    write_new(destination/'score.json', result)
    return result


def structural_check(config):
    from scipy.integrate import solve_ivp
    from embryo.phenotype_screen import equations
    n=4; v=np.array([.7,1.,1.3,1.6]); E=.1*v
    initial=np.array([[.01,2.,8.,12.],[5.,1.,.2,.01],[.5,4.,2.,1.]])
    chem=dict(alpha=10.,K=.9,tau_g=.1,tau_f=.1,eta=.1,theta=.5,length_squared=.4)
    snapshot=dict(volumes=v.tolist(),conductance=(.1*(np.ones((n,n))-np.eye(n))).tolist(),
        secretion=E.tolist(),uptake=(.5*E).tolist(),config=chem)
    state=np.r_[(initial*np.array([v,v,E])).ravel(),np.zeros(3)]
    rhs,jac,geo=equations(snapshot,{},'full',dict(signal_scale=0.,signal_offset=0.))
    t=np.linspace(0,3,61); exact_N=10+(initial[0]-10)*np.exp(-t[:,None]);exact_G=initial[1]*np.exp(-t[:,None]/.1)
    records=[]
    for method in ['Radau','BDF']:
        sol=solve_ivp(rhs,(0,3),state,method=method,jac=jac,t_eval=t,rtol=1e-10,atol=1e-12,max_step=.025)
        if not sol.success:raise RuntimeError(sol.message)
        y=sol.y.T; concentrations=y[:,:3*n]/geo['scale']
        error=float(max(abs(concentrations[:,:n]-exact_N).max(),abs(concentrations[:,n:2*n]-exact_G).max()))
        P,B,U=y[:,3*n:].T;Q=y[:,2*n:3*n].sum(1)
        budget=float(np.max(abs(Q-Q[0]-P+B+U)/np.maximum(1,abs(P)+abs(B)+abs(U))))
        records.append(dict(method=method,gene_exact_error=error,ligand_budget_error=budget,
            ligand_changed=bool(np.max(abs(concentrations[:,2*n:]-initial[2]))>1e-3),
            endpoint_N=concentrations[-1,:n].tolist(),endpoint_G=concentrations[-1,n:2*n].tolist()))
    passed=all(r['gene_exact_error']<1e-7 and r['ligand_budget_error']<1e-8 and r['ligand_changed'] for r in records)
    result=dict(passed=passed,records=records,interpretation='Complete-blockade limit only; no dose or hours calibration, no experimental prediction claimed.',
        sources={str(REPO/p):digest(REPO/p) for p in ['embryo/phenotype_screen.py','embryo/extracellular_amount.py','embryo/regulation.py']})
    write_new(Path(config['root'])/'structural_check.json',result)
    if not passed:raise ValueError('Structural check failed')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['prepare','structural-check','score'])
    parser.add_argument('--predictions',type=Path)
    args=parser.parse_args(); config=read(PROTOCOL)
    if args.action=='prepare': result=prepare(config)
    elif args.action=='structural-check': result=structural_check(config)
    elif args.predictions: result=score(config,args.predictions)
    else: parser.error('--predictions is required for scoring')
    print(json.dumps(result,indent=2,allow_nan=False))
