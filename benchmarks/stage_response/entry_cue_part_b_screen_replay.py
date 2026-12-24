"""Repeat the coarse-screen reference with 16 RK4 steps per native interval."""
import fcntl
import gc
import os
from pathlib import Path
import traceback

import numpy as np
import torch

from embryo.reporting import write_json
from . import entry_cue_part_b as B
from . import entry_cue_part_b_screen as screen
from .entry_cue_native_check import epoch


def subdivide(values, subdivisions):
    values = np.asarray(values)
    weights = (np.arange(subdivisions, dtype=float)/subdivisions).reshape(
        (1, subdivisions) + (1,)*(values.ndim-1))
    inner = values[:-1, None] + weights * np.diff(values, axis=0)[:, None]
    return np.concatenate([inner.reshape((-1,) + values.shape[1:]), values[-1:]])


def replay(folder, chemistry, subdivisions):
    start = B.read(folder/'observations/step-000000.json')
    mechanics = B.read(folder/'mechanical-events.json')
    events = B.read(folder/'regulatory-events.json')
    addresses = {c: a for e in mechanics for c, a in zip(e['children'], e['child_addresses'])}
    q, u = np.array(start['q']), np.array(start['u'])
    amount = np.array(start['paths']['2']['amounts']).transpose(1, 2, 0).copy()
    params = np.array([chemistry[k] for k in ('eta','theta','alpha','K','tau_g','tau_f','length_squared')])
    errors, matching, arm_errors = {}, {}, {}

    def compare(anchor, t, v, ids):
        ref = B.read(folder/(anchor+'.json'))
        if t != ref['time']:
            raise ValueError('Reference anchor time mismatch')
        concentration = amount/B.A.R.REF.scales(v, params[0]).reshape(3, -1, 1)
        check = B.score_anchor(t, [addresses[int(i)] for i in ids],
                               concentration.transpose(2, 0, 1), chemistry)
        matching[anchor] = check['primary_labels'] == ref['primary_labels']
        difference = np.abs(np.log(np.asarray(check['concentrations'])/ref['concentrations']))
        errors[anchor] = float(difference.max())
        arm_errors[anchor] = difference.max(axis=(1, 2)).tolist()

    with np.load(folder/'native-geometry.npz') as archive:
        for i in range(len(events)+1):
            t, v, g, ids = [archive[f'{k}_{i}'] for k in ('times','volumes','graphs','ids')]
            if i == len(events):
                compare('last_cleavage', t[0], v[0], ids)
            # Bound temporary memory independently of the length of the trajectory.
            for a in range(0, len(t)-1, 32):
                block = slice(a, min(len(t), a+33))
                tt, vv, gg = (subdivide(x[block], subdivisions) for x in (t, v, g))
                amount, _ = epoch(np.ascontiguousarray(amount), tt, vv, gg, q, u, params,
                                  np.empty(0, dtype=np.int64))
            if i == len(events):
                compare('t24', t[-1], v[-1], ids)
                break
            event = events[i]
            if event['time'] != t[-1] or event['ids_before'] != ids.tolist():
                raise ValueError('Reference birth schedule mismatch')
            transfer = np.asarray(event['transfer'])
            amount = (amount.transpose(0,2,1) @ transfer.T).transpose(0,2,1).copy()
            q, u = transfer @ q, transfer @ u
            if i == 0:
                for j, (dose, side) in enumerate(B.ARMS):
                    state = np.r_[amount[:,:,j].ravel(), np.zeros(3)]
                    after, _ = B.A.apply_cue(state, event['ids_after'], mechanics[0]['children'], dose, side)
                    amount[:,:,j] = after[:-3].reshape(3, 2)
    return dict(subdivisions=subdivisions, anchor_max_log=errors, primary_labels_agree=matching,
                arm_max_log_in_registration_order=arm_errors)


def main():
    spec, primary = B.read(screen.REG), B.read(B.REG)
    out = Path(spec['output'])
    if B.sha(B.REG) != spec['primary_registration'] or any(B.sha(B.REPO/k) != v for k,v in primary['sources'].items()):
        raise RuntimeError('Registration mismatch')
    if os.environ.get('CUDA_VISIBLE_DEVICES') != spec['gpu_uuid'] or not torch.cuda.is_available():
        raise RuntimeError('Screen GPU unavailable')
    lock = (out/'coordinator.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    cfg = dict(primary['baseline_config'], grid=spec['grid'], dt=spec['dt'],
               steps=round(24/spec['dt']), save_every=round(.15/spec['dt']))
    outcomes = {}
    try:
        for ori in ('oblique', 'aligned'):
            folder = out/ori
            task = dict(name=ori, orientation=ori, clock='screen')
            write_json(out/'status.json', dict(active=ori, state='running',
                       completed=list(outcomes), updated_utc=B.now(), reference_subdivisions=16))
            if not (folder/'forward.json').exists():
                prior = {a:B.sha(folder/(a+'.json')) for a in B.ANCHORS if (folder/(a+'.json')).exists()}
                result = B.case(folder, task, cfg, primary)
                if any(B.sha(folder/(a+'.json')) != sha for a,sha in prior.items()):
                    raise RuntimeError('Restart changed previously saved GPU anchors')
                write_json(folder/'forward.json', result)
                gc.collect()
                torch.cuda.empty_cache()
            result = B.read(folder/'forward.json')
            result['independent'] = replay(folder, primary['chemistry'], 16)
            write_json(folder/'result.json', result)
            outcomes[ori] = result
    except Exception:
        write_json(out/'screen-replay-failure.json', dict(active=ori, error=traceback.format_exc()))
        write_json(out/'status.json', dict(active=ori,state='failed',completed=list(outcomes),updated_utc=B.now()))
        raise
    write_json(out/'result.json', outcomes)
    write_json(out/'status.json', dict(state='complete', completed=list(outcomes),
                                       reference_subdivisions=16, updated_utc=B.now()))


if __name__ == '__main__':
    main()
