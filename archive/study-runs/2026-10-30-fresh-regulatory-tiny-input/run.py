"""Fixed tiny-input experiment using qualified moving-geometry amount equations."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import importlib.util
from itertools import product
from multiprocessing import get_context
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

REPO = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))
from embryo.regulatory_impulse import redistribute_first_daughters

spec = importlib.util.spec_from_file_location('qualified_reference',
    REPO / 'archive/study-reviews/2026-10-30-fresh-regulatory-reference/run.py')
R = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = R
spec.loader.exec_module(R)
np = R.np
ROOT = R.SOURCE.with_name('fresh-regulatory-tiny-input')
CONFIRM = R.SOURCE.with_name('fresh-regulatory-reference-confirmation')


def design():
    return [dict(key=f'{clock}_{arm}_{method}_{level}', clock=clock, arm=arm,
        source=f'h1201_control_{clock}', epsilon=0. if arm == 'zero' else 1e-6,
        method=method, level=level, rtol=rtol, atol=rtol/100, max_step=.0046875)
        for clock, arm, method, (level, rtol) in product(('fine', 'refined'),
            ('zero', 'tiny'), ('Radau', 'BDF'), (('reference', 1e-12), ('tighter', 1e-13)))]


def prepare():
    assert not ROOT.exists(), 'Never overwrite an earlier attempt'
    accepted = R.read(CONFIRM / 'review.json')
    assert accepted['scoped_aggregate_trajectory_accepted']
    assert accepted['independent_histories']==[1201] and accepted['branch']=='control'
    status = R.read(CONFIRM / 'status.json')
    assert status['state']=='complete_reviewed' and status['review_sha256']==R.sha(CONFIRM/'review.json')
    pins = dict(accepted['pinned_sha256'])
    R.verify(dict(pinned_sha256=pins))
    old = R.read(R.SOURCE / 'protocol.json')
    assert old['config']['branches']['control'] == dict(cg=0., ca=0., chi=0.)
    preflight = R.read(HERE / 'preflight.json')
    assert preflight['passed']
    for file,digest in preflight['source_hashes'].items():
        assert R.sha(file)==digest,file
    reused, pending = [], []
    for job in design():
        folder = None
        if job['arm'] == 'zero':
            if job['level'] == 'reference':
                folder = R.DEST / f"{job['clock']}_{job['method']}_stricter_quarter_step"
            elif job['clock'] == 'refined':
                folder = CONFIRM / f"refined_{job['method']}_confirmation_quarter_step"
        if folder is None:
            pending.append(job)
        else:
            result = R.read(folder / 'result.json')
            assert result['complete'] and result['passed']
            for key in ('clock', 'method', 'rtol', 'max_step'):
                assert result['job'][key] == job[key]
            assert abs(result['job']['atol']/job['atol']-1) < 1e-14
            for name, digest in result['files'].items():
                assert R.sha(folder / name) == digest
            reused.append(dict(job=job, folder=str(folder), reused=True))
    assert len(reused) == 6 and len(pending) == 10
    extras = [Path(__file__), HERE/'review.py', HERE/'preflight.py', HERE/'preflight.json', HERE/'tests.log',
        REPO/'embryo/regulatory_impulse.py', REPO/'tests/test_regulatory_impulse.py',
        REPO/'docs/fresh_regulatory_tiny_input.md', CONFIRM/'review.json', CONFIRM/'status.json',
        CONFIRM/'protocol.json', REPO/'docs/fresh_regulatory_reference_confirmation_assessment.md']
    extras += [R.SOURCE/f'h1201_control_{clock}'/'initial-signature.json' for clock in ('fine','refined')]
    for row in reused:
        extras += [Path(row['folder'])/name for name in ('result.json','native.npz','samples.json')]
    pins.update({str(f): R.sha(f) for f in extras})
    protocol = dict(created_utc=R.now(), root=str(ROOT), source=str(R.SOURCE),
        confirmation=str(CONFIRM), all_jobs=design(), jobs=pending, reused=reused,
        chemistry=old['config']['chemistry'], limits=old['config']['limits'], workers=4,
        independent_histories=[1201], branch='control', gpu_required=False,
        epsilon=1e-6, input_direction='lineage 1 to lineage 0 at first abscission',
        duration=24., observation_interval=.15, continuous_effect_floor=.01,
        uncertainty_multiplier=5., onset_shift_floor=.30,
        scope='Tiny chemical input on recorded moving feedback-off geometry; one history; no new GPU trajectory',
        pinned_sha256=pins, environment=dict(python=sys.version, executable=sys.executable,
            numpy=np.__version__, scipy=R.scipy.__version__))
    R.verify(protocol)
    ROOT.mkdir()
    (ROOT/'sources').mkdir()
    for f in extras[:8]:
        (ROOT/'sources'/f.name).write_bytes(f.read_bytes())
    R.write(ROOT/'protocol.json', protocol)
    R.write(ROOT/'status.json', dict(state='prepared', completed=0, total=10,
        protocol_sha256=R.sha(ROOT/'protocol.json'), updated_utc=R.now()))
    print(dict(root=str(ROOT), integrations=10, reused=6, pins=len(pins)), flush=True)


def solve(job):
    p = R.read(ROOT/'protocol.json')
    c, limits = p['chemistry'], p['limits']
    src, folder = R.SOURCE/job['source'], ROOT/job['key']
    folder.mkdir()
    begin = time.monotonic()
    try:
        history = R.read(src/'history.json')
        events, mechanics = R.read(src/'events.json'), R.read(src/'mechanical-events.json')
        with np.load(src/'native-geometry.npz') as z:
            arrays = dict(z)
        geos = [R.REF.Geometry(arrays, i) for i in range(32)]
        maps = [R.REF.transfer(e) for e in mechanics]
        assert len(events) == len(maps) == 31 and len(history) == 161
        assert mechanics[0]['parent_address'] == '' and mechanics[0]['child_addresses'] == ['0','1']
        for i, (e, m, T) in enumerate(zip(events, mechanics, maps)):
            assert e['time'] == m['time'] == geos[i].t[-1] == geos[i+1].t[0]
            assert e['ids_before'] == geos[i].ids and e['ids_after'] == geos[i+1].ids
            np.testing.assert_array_equal(T, e['transfer'])
            np.testing.assert_array_equal(e['volumes_before'], geos[i].v[-1])
            np.testing.assert_array_equal(e['volumes_after'], geos[i+1].v[0])
        records = [dict(time=h['time'], ids=h['ids'], values=np.array(h['paths']['2']['concentrations'])[0]) for h in history]
        for e in events:
            for side in ('before','after'):
                v = np.array(e['volumes_'+side])
                records.append(dict(time=e['time'], ids=e['ids_'+side],
                    values=np.array(e['paths']['2'][side])[0]/R.REF.scales(v,c['eta']).reshape(3,-1)))
        initial = np.array(history[0]['paths']['2']['amounts'])[0].ravel()
        state = np.r_[initial, 0., 0., 0.]
        initial_ligand = initial[2:].sum()
        q, u = np.array(history[0]['q']), np.array(history[0]['u'])
        native, samples = {}, []
        errors = dict(budget=0., event=0., birth=0., volume=0., impulse=0.)
        online = 0.
        stats = np.zeros(3, dtype=np.int64)
        for epoch, geo in enumerate(geos):
            n = len(geo.ids)
            states, internal, counts = R.integrate(geo, state, q, u, c,
                job['method'], job['rtol'], job['atol'], job['max_step'])
            stats += counts
            for values in (states, internal):
                assert np.isfinite(values).all() and np.all(values[:,:-3] > 0)
                P, B, U = values[:,-3:].T
                denominator = np.maximum(1., np.maximum(initial_ligand,np.maximum(abs(P),abs(B)+abs(U))))
                errors['budget'] = max(errors['budget'], float((abs(values[:,2*n:3*n].sum(1)-initial_ligand-P+B+U)/denominator).max()))
            native.update({f'times_{epoch}':geo.t, f'ids_{epoch}':np.array(geo.ids), f'amount_states_{epoch}':states})
            for row in records:
                if row['ids'] != geo.ids:
                    continue
                ix = int(np.argmin(abs(geo.t-row['time'])))
                assert abs(geo.t[ix]-row['time']) < 1e-9
                y = (states[ix,:-3]/R.REF.scales(geo.v[ix],c['eta'])).reshape(3,n)
                if job['arm'] == 'zero':
                    online = max(online, R.logerr(y,row['values']))
                samples.append(dict(time=row['time'], ids=geo.ids, concentrations=y.tolist(), budget=states[ix,-3:].tolist()))
            state = states[-1].copy()
            if epoch < 31:
                for name, value in (('q',q),('u',u)):
                    np.testing.assert_allclose(value,events[epoch][name+'_before'],rtol=0,atol=1e-13)
                state, q, u, err = R.birth(state,maps[epoch],geo.v[-1],geos[epoch+1].v[0],q,u,c['eta'])
                for key,value in err.items():
                    errors[key] = max(errors[key],value)
                for name,value in (('q',q),('u',u)):
                    np.testing.assert_allclose(value,events[epoch][name+'_after'],rtol=0,atol=1e-13)
                if epoch == 0:
                    state, kick = redistribute_first_daughters(state,geos[1].ids,mechanics[0]['children'],job['epsilon'])
                    kick.update(time=float(geo.t[-1]), ids=geos[1].ids, addresses=['0','1'])
                    R.write(folder/'impulse.json',kick)
                    errors['impulse'] = kick['conservation_error']
            R.write(folder/'progress.json',dict(epoch=epoch+1,epochs=32,time=float(geo.t[-1]),
                seconds=time.monotonic()-begin,updated_utc=R.now()))
        assert len(samples) == 223
        np.savez_compressed(folder/'native.npz',**native)
        R.write(folder/'samples.json',samples)
        bounds = dict(budget=limits['continuous_budget'],event=limits['event_budget'],
            birth=limits['birth_log'],volume=limits['event_volume_adjustment'],impulse=1e-14)
        checks = {k:errors[k] < bound for k,bound in bounds.items()}
        if job['arm'] == 'zero':
            checks['online'] = online < limits['online_reference_log']
        result = dict(job=job,complete=True,passed=all(checks.values()),checks=checks,errors=errors,
            online_reference_log=online if job['arm']=='zero' else None,
            nfev=int(stats[0]),njev=int(stats[1]),nlu=int(stats[2]),matched_records=223,
            epochs=32,native_knots=sum(len(g.t) for g in geos),seconds=time.monotonic()-begin,
            completed_utc=R.now(),files={name:R.sha(folder/name) for name in ('native.npz','samples.json','impulse.json')})
        R.write(folder/'result.json',result)
        return result
    except Exception:
        R.write(folder/'failure.json',dict(error=traceback.format_exc(),seconds=time.monotonic()-begin,updated_utc=R.now()))
        raise


def run():
    with (ROOT/'coordinator.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        p = R.read(ROOT/'protocol.json')
        s = R.read(ROOT/'status.json')
        assert s['state']=='prepared' and s['protocol_sha256']==R.sha(ROOT/'protocol.json')
        for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
            assert os.environ.get(key)=='1'
        R.verify(p)
        completed, failures = [], []
        begin = time.monotonic()
        R.write(ROOT/'status.json',dict(state='running',completed=0,total=10,updated_utc=R.now()))
        try:
            # Start expensive tighter solves first; scheduling changes no scientific input.
            jobs = sorted(p['jobs'], key=lambda j:(j['rtol'],j['method']!='Radau',j['clock']))
            with ProcessPoolExecutor(4,mp_context=get_context('spawn')) as pool:
                futures = {pool.submit(solve,job):job for job in jobs}
                for future in as_completed(futures):
                    try:
                        result = future.result()
                        completed.append(result)
                        print(result['job']['key'],result['passed'],result['seconds'],flush=True)
                    except Exception:
                        failures.append(dict(job=futures[future],error=traceback.format_exc()))
                    R.write(ROOT/'status.json',dict(state='running',completed=len(completed),total=10,
                        failures=failures,seconds=time.monotonic()-begin,updated_utc=R.now()))
            if failures:
                raise RuntimeError(str(failures))
            records = p['reused'] + [dict(job=x['job'],folder=str(ROOT/x['job']['key']),reused=False) for x in completed]
            R.write(ROOT/'collected.json',dict(records=records,protocol_sha256=R.sha(ROOT/'protocol.json')))
            R.verify(p)
            R.write(ROOT/'status.json',dict(state='saved_data_review',completed=10,total=10,updated_utc=R.now()))
            with (HERE/'review.log').open('xb') as log:
                audit = subprocess.run([sys.executable,str(HERE/'review.py')],cwd=REPO,stdout=log,stderr=subprocess.STDOUT)
            if audit.returncode:
                raise RuntimeError('Saved-data audit execution failed; see review.log')
            report = R.read(ROOT/'review.json')
            R.write(ROOT/'status.json',dict(state='complete_reviewed' if report['numerical_passed'] else 'failed_reviewed',
                passed=report['numerical_passed'],review_integrity_passed=report['review_integrity_passed'],
                completed=10,total=10,seconds=time.monotonic()-begin,review_sha256=R.sha(ROOT/'review.json'),updated_utc=R.now()))
            print('Reviewed:',report['numerical_passed'],'seconds',time.monotonic()-begin,flush=True)
        except Exception:
            R.write(ROOT/'status.json',dict(state='failed',error=traceback.format_exc(),
                completed=len(completed),total=10,updated_utc=R.now()))
            raise


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=('prepare','run'))
    args=parser.parse_args()
    prepare() if args.action=='prepare' else run()
