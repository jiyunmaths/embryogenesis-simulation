"""Register, preflight and run online chemistry on unchanged GPU mechanics."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
import argparse, gc, importlib.util, json, math, shutil, time, traceback
from datetime import datetime, timezone
import numpy as np
import torch
from embryo.event_compartment_replay import EventCompartmentReplay
from embryo.regulatory_torch import OnlineRegulatoryState, TorchAmountNetwork
from embryo.regulatory_online_gpu import OnlineRegulatoryInheritanceGpu
from embryo.inheritance_gpu import InheritanceGpu
from embryo.geometry_recording import compact_geometry
from embryo.qualify_development_gpu import exact
from embryo.inheritance_assays import event_check
from embryo.frozen_assays import digest, write

HERE = Path(__file__).resolve().parent
read = lambda f: json.loads(Path(f).read_text())
now = lambda: datetime.now(timezone.utc).isoformat()
spec = importlib.util.spec_from_file_location('dense_collector', HERE.parent/'2026-10-28-extracellular-geometry-refinement/collect.py')
collector = importlib.util.module_from_spec(spec); spec.loader.exec_module(collector)


def verify(p):
    for group in ('source_sha256', 'input_sha256'):
        for f, h in p[group].items():
            if digest(f) != h: raise ValueError('Changed pinned file: '+f)


def prepare(config):
    c = read(config); root = Path(c['root']); ref = Path(c['reference'])
    if root.exists(): raise FileExistsError(root)
    a = read('docs/extracellular_geometry_refinement_assessment.json')
    assert a['scoped_numerical_acceptance'] and a['recovery_root'] == str(ref)
    assert digest(a['review_path']) == a['review_sha256']
    prior = read(ref/'protocol.json'); verify(prior)
    gp = read(ref.parent/'geometry-protocol.json')
    hashes = dict(gp['source_sha256']); hashes.update(prior['source_sha256'])
    for f, h in hashes.items(): assert digest(f) == h, f
    inputs = [Path(config), ref/'protocol.json', ref/'summary.json', ref.parent/'geometry-protocol.json',
              ref.parent/'geometry-summary.json', Path(a['review_path']), Path('docs/extracellular_geometry_refinement_assessment.json'), Path(prior['formation'])]
    for source in gp['sources'].values(): inputs.extend(Path(f) for f in source.values())
    for source in prior['sources'].values(): inputs.extend(Path(f) for f in source.values())
    for clock in c['clocks']:
        for start in ('near_uniform', 'patterned'):
            inputs.append(ref/f'{clock}_{start}_moving/Radau.npz')
    files = [Path(__file__), HERE/'review.py', HERE/'report.py', HERE/'pipeline.py',
             Path('embryo/regulatory_torch.py'), Path('embryo/regulatory_online_gpu.py'),
             Path('tests/test_regulatory_torch.py'), Path('tests/test_online_regulation_review.py'), Path(c['design'])]
    hashes.update({str(f.resolve()):digest(f) for f in files})
    p = dict(created_utc=now(), config=c, chemistry=prior['config'], sources=gp['sources'],
             reference_sources=prior['sources'], formation=prior['formation'],
             physical_limits=gp['physical_limits'], original_event_count=gp['original_event_count'], mother_ids=gp['mother_ids'],
             source_sha256=hashes, input_sha256={str(f.resolve()):digest(f) for f in inputs},
             independent_histories=[1101], new_histories=0)
    root.mkdir(parents=True)
    for f in files:
        target = root/'source_snapshot'/f.resolve().relative_to(Path.cwd())
        target.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(f, target)
    write(root/'protocol.json', p); write(root/'status.json', dict(state='prepared', updated_utc=now()))
    print('Registered online regulation', flush=True)


def initial(p):
    with np.load(p['formation']) as z:
        return np.stack((z['Radau'][0].reshape(3, -1), z['Radau'][-1].reshape(3, -1)))


def logerr(a, b):
    assert np.isfinite(a).all() and np.isfinite(b).all() and np.all(a > 0) and np.all(b > 0)
    return float(np.max(abs(np.log(a/b))))


def preflight(root):
    root = Path(root); p = read(root/'protocol.json'); verify(p); torch.set_num_threads(1)
    c = p['chemistry']; s = p['reference_sources']['refined']; started = time.monotonic()
    replay = EventCompartmentReplay(read(s['rows']), read(s['events']), read(s['sides']), p['config']['duration'])
    v, g, _ = replay.geometry(0., replay.initial_ids)
    cpu = lambda x: torch.as_tensor(x, dtype=torch.float64)
    gpu = lambda x: torch.as_tensor(x, dtype=torch.float64, device='cuda')
    q, u = c['eta']*v, (1-c['theta'])*c['eta']*v
    a = initial(p)*np.stack((v, v, c['eta']*v))
    m0 = TorchAmountNetwork(*map(cpu, (v, g, q, u)), c)
    m1 = TorchAmountNetwork(*map(gpu, (v, g, q, u)), c)
    f0, b0 = m0.rhs_and_budget(cpu(a)); f1, b1 = m1.rhs_and_budget(gpu(a))
    kernel_error = max(float(((x-y.cpu()).abs()/x.abs().clamp_min(1)).max()) for x, y in ((f0, f1), (b0, b1)))
    aa, ee, bb, nn = m0.advance(cpu(a), torch.zeros_like(cpu(a)), p['config']['preflight_step'])
    ab, eb, bc, nc = m1.advance(gpu(a), torch.zeros_like(gpu(a)), p['config']['preflight_step'])
    kernel_error = max(kernel_error, logerr(aa.numpy(), ab.cpu().numpy()))
    assert kernel_error < p['config']['limits']['cuda_kernel'] and nn == nc
    r = OnlineRegulatoryState(0., replay.initial_ids, gpu(v), gpu(g), gpu(initial(p)), c)
    refs = [dict(np.load(Path(p['config']['reference'])/f'refined_{start}_moving/Radau.npz')) for start in ('near_uniform', 'patterned')]
    max_errors = {k: np.zeros(2) for k in (1, 2)}
    samples = []
    for lo, hi in zip(replay.knots[:-1], replay.knots[1:]):
        steps = max(1, math.ceil((hi-lo)/p['config']['preflight_step']-1e-9))
        for t in np.linspace(lo, hi, steps+1)[1:]:
            v, g, _ = replay.geometry(t, r.ids); r.advance_to(t, gpu(v), gpu(g))
        _, C = replay.maps(r.ids)
        for k in (1, 2):
            leaf = r.concentrations(k).cpu().numpy()@C
            for j, ref in enumerate(refs):
                ix = np.flatnonzero(abs(ref['times']-hi) < 1e-9)[0]
                max_errors[k][j] = max(max_errors[k][j], logerr(leaf[j], ref['leaf'][ix]))
        event = next((e for e in replay.events if abs(e['time']-replay.origin-hi) < 1e-9), None)
        if event:
            v, g, _ = replay.geometry(hi, event['ids_after'])
            r.divide(dict(event, time=hi), gpu(v), gpu(g))
        samples.append(dict(time=float(hi), half=r.concentrations(2).cpu().tolist(), ids=r.ids.copy()))
    passed = max(max_errors[2]) < p['config']['limits']['chemical_log']
    result = dict(passed=bool(passed), kernel_error=kernel_error,
                  replay_errors={str(k):v.tolist() for k,v in max_errors.items()},
                  event_error=r.max_event_error, birth_log=r.max_birth_log,
                  budget_error=r.max_budget_error, substeps=r.max_substeps,
                  seconds=time.monotonic()-started, protocol_sha256=digest(root/'protocol.json'))
    write(root/'preflight.json', result); write(root/'preflight-history.json', samples)
    print(json.dumps(result, indent=2), flush=True)
    if not passed: raise RuntimeError('GPU chemistry preflight failed; preserve result')


def observation(sim, origin):
    r = sim.regulatory
    return dict(time=sim.time, elapsed=sim.time-origin, ids=r.ids.copy(), volumes=r.v.cpu().tolist(),
                q=r.q.cpu().tolist(), u=r.u.cpu().tolist(),
                paths={str(k):dict(amounts=r.amounts[k].cpu().tolist(), concentrations=r.concentrations(k).cpu().tolist(),
                    correction=r.corrections[k].cpu().tolist(), budget=r.budgets[k].cpu().tolist()) for k in (1,2)})


def live(root, clock, p):
    source = p['sources'][clock]; folder = root/clock; folder.mkdir(); started = time.monotonic()
    sim = OnlineRegulatoryInheritanceGpu.restore(source['initial.npz']); sim.attach_regulation(initial(p), p['chemistry'])
    plain = InheritanceGpu.restore(source['initial.npz'])
    for k in range(9):
        if k: sim.step(); plain.step()
        exact(sim, plain)
    write(folder/'prefix.json', dict(passed=True, steps=8, seconds=time.monotonic()-started))
    del sim, plain; gc.collect(); torch.cuda.empty_cache()
    sim = OnlineRegulatoryInheritanceGpu.restore(source['initial.npz']); sim.attach_regulation(initial(p), p['chemistry'])
    origin = sim.time; steps = round(p['config']['duration']/sim.config.dt)
    every = round(p['config']['record_interval']/sim.config.dt)
    assert abs(steps*sim.config.dt-p['config']['duration']) < 1e-10
    assert abs(every*sim.config.dt-p['config']['record_interval']) < 1e-10
    previous_rows = read(p['reference_sources'][clock]['rows'])
    previous_events = read(p['reference_sources'][clock]['events'])
    history = []; matched = 0; event_count = 0; last_status = 0.
    quality_max = dict(max_volume_error=0., min_radius=1e100, max_clipping=0., dilution_amount_error=0.)
    for k in range(steps+1):
        if k: sim.step()
        quality = sim.audit()
        assert quality['dilution_amount_error'] < p['physical_limits']['dilution_amount_error_max']
        for key in quality_max:
            quality_max[key] = (min if key=='min_radius' else max)(quality_max[key], quality[key])
        events = sim.event_audits[p['original_event_count']:]
        while event_count < len(events):
            e = events[event_count]; event_check(e, p)
            assert e == previous_events[event_count]
            event_count += 1
        if k % every == 0:
            row = compact_geometry(sim)
            for key in ('time','ids','volumes','centers','delta','chemistry','polarity'):
                assert row[key] == previous_rows[matched][key], key
            matched += 1; history.append(observation(sim, origin))
        seconds = time.monotonic()-started
        if seconds-last_status >= 30 or k == steps:
            status = dict(state='online_running', clock=clock, elapsed=k*sim.config.dt, duration=p['config']['duration'],
                steps=k, total_steps=steps, seconds=seconds, events=event_count, matched=matched,
                ligand_budget_error=sim.regulatory.max_budget_error, updated_utc=now())
            write(root/'status.json', status); write(folder/'progress.json', status)
            write(folder/'history.json', history); write(folder/'events.json', sim.regulatory.events)
            last_status = seconds
            print(clock, round(k*sim.config.dt,4), '/', p['config']['duration'], 'events', event_count, flush=True)
    assert matched == 161 and event_count == len(sim.regulatory.events) == 16
    collector.checkpoint_equal(sim, source['split.npz'])
    arrays = {}
    for i, epoch in enumerate(sim.native_epochs):
        arrays[f'times_{i}'] = np.array([x[0]-origin for x in epoch])
        arrays[f'ids_{i}'] = np.array(epoch[0][1])
        arrays[f'volumes_{i}'] = np.array([x[2] for x in epoch])
        arrays[f'graphs_{i}'] = np.array([x[3] for x in epoch])
    np.savez_compressed(folder/'native-geometry.npz', **arrays)
    write(folder/'mechanical-events.json', events)
    limits = p['config']['limits']; comparisons = []
    refroot = Path(p['config']['reference'])
    leaves = [child for mother in p['mother_ids'] for e in events if e['parent']==mother for child in e['children']]
    family = {child:e['parent'] for e in events for child in e['children']}
    def leaf(y, ids):
        return np.asarray(y)[..., [ids.index(ch if ch in ids else family[ch]) for ch in leaves]]
    common = [row for row in history if abs(row['elapsed']/.15-round(row['elapsed']/.15)) < 1e-8]
    for j, start in enumerate(('near_uniform','patterned')):
        with np.load(refroot/f'{clock}_{start}_moving/Radau.npz') as z: reference = z['common_leaf']
        online = np.array([leaf(row['paths']['2']['concentrations'][j], row['ids']) for row in common])
        error = logerr(online, reference)
        step_error = max(logerr(np.array(row['paths']['1']['concentrations'])[j], np.array(row['paths']['2']['concentrations'])[j]) for row in history)
        for e in sim.regulatory.events:
            for side in ('before','after'):
                step_error = max(step_error, logerr(np.array(e['paths']['1'][side])[j], np.array(e['paths']['2'][side])[j]))
        comparisons.append(dict(start=start, reference_log=error, substep_log=step_error,
            passed=error<limits['recorded_geometry_log'] and step_error<limits['chemical_log']))
    r = sim.regulatory
    result = dict(clock=clock, passed=all(x['passed'] for x in comparisons), comparisons=comparisons,
                  full_endpoint_bitwise_equal=True, matched_observations=matched, event_count=event_count,
                  quality=quality_max, budget_error=r.max_budget_error, event_error=r.max_event_error,
                  birth_log=r.max_birth_log, volume_adjustment=r.max_volume_adjustment,
                  max_chemical_substeps=r.max_substeps, seconds=time.monotonic()-started,
                  files={name:dict(path=str(folder/name),sha256=digest(folder/name)) for name in
                         ('history.json','events.json','mechanical-events.json','native-geometry.npz','prefix.json')})
    write(folder/'result.json', result)
    del sim; gc.collect(); torch.cuda.empty_cache()
    return result


def run(root):
    root = Path(root); p = read(root/'protocol.json'); verify(p); torch.set_num_threads(1)
    pre = read(root/'preflight.json')
    assert pre['passed'] and pre['protocol_sha256'] == digest(root/'protocol.json')
    started = time.monotonic(); results = []
    try:
        for clock in p['config']['clocks']: results.append(live(root, clock, p))
        verify(p)
        summary = dict(results=results, passed=all(x['passed'] for x in results),
                       seconds=time.monotonic()-started, protocol_sha256=digest(root/'protocol.json'))
        write(root/'summary.json', summary)
        write(root/'status.json', dict(state='completed_pending_audit', passed=summary['passed'], updated_utc=now()))
    except BaseException as error:
        write(root/'status.json', dict(state='stopped', error=repr(error), traceback=traceback.format_exc(), updated_utc=now()))
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('action', choices=['prepare','preflight','run'])
    parser.add_argument('--config', default='docs/online_regulation_config.json'); parser.add_argument('--root')
    args = parser.parse_args(); root = args.root or read(args.config)['root']
    if args.action == 'prepare': prepare(args.config)
    elif args.action == 'preflight': preflight(root)
    else: run(root)
