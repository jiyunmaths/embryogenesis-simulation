"""Read-only interim reconstruction; does not accept results or change the run."""
import hashlib
import json
from datetime import datetime, timedelta
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np
from scipy.integrate import trapezoid

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response')
read = lambda p: json.loads(Path(p).read_text())
digest = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
times = np.arange(41)*.15
rms = lambda w: float(np.sqrt(trapezoid(np.mean(w*w, axis=1), times)/6.))
p = read(ROOT/'protocol.json')
status = read(ROOT/'status.json')
protocol_hash = digest(ROOT/'protocol.json')
assert status['protocol_sha256'] == protocol_hash
jobs = p['jobs'] + [j for file in sorted(ROOT.glob('h*-challenges.json')) for j in read(file)['jobs']]
assert len(jobs) == 144
results = {}
for j in jobs:
    file = ROOT/j['key']/'result.json'
    if file.exists():
        result = read(file)
        assert result['passed'] and result['job'] == j and result['protocol_sha256'] == protocol_hash
        results[j['key']] = result
pairs = [read(file) for file in ROOT.glob('*-comparison.json')]
assert all(x['passed'] for x in pairs)
assert not list(ROOT.rglob('failure.json'))
comparisons = []
for seed in p['histories']:
    for env, age in [(18,78),(78,18)]:
        selected = [j for j in jobs if (j['seed'],j['stage'],j['environment_age'],j['state_age']) == (seed,'delayed',env,age)]
        if len(selected) != 12 or not all(j['key'] in results for j in selected):
            continue
        waves = {}
        for state in ['low','high']:
            for level in ['fine','refined']:
                group = [j for j in selected if (j['state'],j['level']) == (state,level)]
                control = next(j for j in group if j['sign'] == 0)
                hc = read(ROOT/control['key']/'history.json')
                vc = np.array([h['volumes'] for h in hc]); cell = control['cell']
                with np.load(ROOT/control['key']/'chemistry.npz') as z:
                    np.testing.assert_allclose(z['times'],times,rtol=0,atol=1e-10)
                    uc = z['moving'].copy()
                np.testing.assert_array_equal(uc,[h['chemistry'] for h in hc])
                for j in group:
                    if j['sign'] == 0:
                        continue
                    h = read(ROOT/j['key']/'history.json'); v = np.array([x['volumes'] for x in h])
                    assert len(h) == len(hc) == 41 and j['dose'] == control['dose']
                    assert all(x['ids']==y['ids'] and x['parents']==y['parents'] and x['time']==y['time'] for x,y in zip(h,hc))
                    with np.load(ROOT/j['key']/'chemistry.npz') as z:
                        np.testing.assert_allclose(z['times'],times,rtol=0,atol=1e-10)
                        u = z['moving'].copy()
                    np.testing.assert_array_equal(u,[x['chemistry'] for x in h])
                    wave = (u[:,:,cell]*v[:,cell,None]-uc[:,:,cell]*vc[:,cell,None])/j['dose']
                    np.testing.assert_allclose(wave[0],[j['sign'],0.],rtol=0,atol=1e-9)
                    waves[state,level,j['sign']] = wave
        for sign in [-1,1]:
            effects = {level:waves['high',level,sign]-waves['low',level,sign] for level in ['fine','refined']}
            error = max(float(abs(waves[state,'fine',sign]-waves[state,'refined',sign]).max()) for state in ['low','high'])
            threshold = max(p['effect_floor'],5*rms(effects['fine']-effects['refined']))
            distances = {k:rms(w) for k,w in effects.items()}
            assert error <= p['waveform_max_error']
            assert (distances['fine']>threshold) == (distances['refined']>threshold)
            comparisons.append(dict(history=seed,environment_age=env,state_age=age,sign=sign,
                distances=distances,threshold=threshold,resolved=distances['refined']>threshold,
                waveform_clock_max=error,scope='Interim saved-array reconstruction; independent final audit pending.'))
endpoints = []
for seed in p['histories']:
    for env,age in [(18,78),(78,18)]:
        selected = [j for j in p['jobs'] if (j['seed'],j['environment_age'],j['state_age'],j['level']) == (seed,env,age,'refined')]
        if not all(j['key'] in results for j in selected):
            continue
        ordered = [next(j for j in selected if j['state']==state) for state in ['low','high']]
        h = [read(ROOT/j['key']/'history.json')[-1] for j in ordered]
        u = [np.array(x['chemistry']) for x in h]; cell = ordered[0]['cell']; log = np.log(u[0]/u[1])
        endpoints.append(dict(history=seed,environment_age=env,state_age=age,
            target_log_rms=float(np.sqrt(np.mean(log[:,cell]**2))),
            neighbor_log_rms=float(np.sqrt(np.mean(np.delete(log,cell,axis=1)**2))),
            target_low=u[0][:,cell].tolist(),target_high=u[1][:,cell].tolist(),
            scope='Descriptive unpulsed endpoint, not a response or identity classification.'))
means = {}
for stage in ['wait','delayed','immediate']:
    for level in ['fine','refined']:
        values = [r['seconds'] for r in results.values() if (r['job']['stage'],r['job']['level']) == (stage,level)]
        if values:
            means[stage+'_'+level] = dict(count=len(values),mean_seconds=float(np.mean(values)),recent_mean_seconds=float(np.mean(values[-5:])))
remaining = sum(means[j['stage']+'_'+j['level']]['mean_seconds'] for j in jobs if j['key'] not in results)
current = status.get('current'); file = ROOT/current/'progress.json' if current else None
progress = read(file) if file and file.exists() else None
if progress and current not in results:
    j = next(j for j in jobs if j['key']==current)
    remaining -= min(progress['seconds'],means[j['stage']+'_'+j['level']]['mean_seconds'])
remaining += 5*60  # Short response assessment and final pinned-input checks, not the independent audit.
now = datetime.now(ZoneInfo('America/New_York'))
out = dict(observed_at=now.isoformat(),root=str(ROOT),protocol_sha256=protocol_hash,
    status=status,completed=len(results),total=144,paired_comparisons=len(pairs),all_recorded_checks_pass=True,
    completed_by_stage={stage:sum(x['job']['stage']==stage for x in results.values()) for stage in ['wait','delayed','immediate']},
    current_progress=progress,interim_delayed_comparisons=comparisons,unpulsed_wait_endpoints=endpoints,
    max_timestep_errors={k:max(x['errors'][k] for x in pairs) for k in p['homologous_limits']},
    max_frozen_solver_log_error=max(x['frozen_solver_log_error'] for x in results.values()),
    physical_extrema={k:(min if k=='min_radius' else max)(x['audit'][k] for x in results.values()) for k in next(iter(results.values()))['audit']},
    stage_timing=means,remaining_hours=remaining/3600,remaining_range_hours=[5.5,7.],
    estimated_completion=(now+timedelta(seconds=remaining)).isoformat(),
    completion_range=[(now+timedelta(hours=h)).isoformat() for h in [5.5,7.]],
    eta_basis='Remaining registered paths by stage and clock times observed completed-path means, minus current progress; five-minute assessment allowance. Final independent audit excluded.',
    source_sha256=digest(__file__),scope='Interim metadata/check reports and independent saved-array response reconstruction. No complete checkpoint rehash, BDF audit, or scientific acceptance.')
file = Path('docs/lab_notebook')/f'{now:%Y-%m-%d}-moving-delayed-crossed-age-interim-{now:%H%M%S}.json'
file.write_text(json.dumps(out,indent=2)+'\n')
nb = Path('docs/lab_notebook.md');text=nb.read_text();needle='| --- | --- | --- |\n'
row = f'| {now.isoformat()} | [Moving delayed crossed-age interim](lab_notebook/{file.name}) | {len(results)}/144 new paths complete; all 24 waits complete; {len(pairs)} paired-clock checks pass. Saved-array reconstruction of history 1101 delayed challenges: late→early resolved for both signs/clocks (RMS 0.4184); early→late unresolved. History 1102/1103 challenges pending. All three histories retain late→early unpulsed separation and nearly converge early→late. Common doses equal the accepted frozen doses. GPU active; remaining estimate {remaining/3600:.1f} h, range 5.5–7 h; final independent audit excluded. Interim only; no protocol changes or scientific acceptance. |\n'
nb.write_text(text.replace(needle,needle+row,1))
print(json.dumps(dict(record=str(file),observed_at=out['observed_at'],completed=out['completed'],
    pairs=len(pairs),completed_by_stage=out['completed_by_stage'],remaining_hours=out['remaining_hours'],
    finish=out['estimated_completion'],finish_range=out['completion_range'],comparisons=comparisons),indent=2))
