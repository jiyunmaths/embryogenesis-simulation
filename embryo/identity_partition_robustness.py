"""One conservative opposing amount partition after regulatory establishment.

The qualified native ODE and accepted checkpoint representation are reused
unchanged. Only this new event map differs: left/right capacity fractions are
0.45/0.55, G amounts split0.35/0.65 and N amounts0.55/0.45. R and physical
ligand amounts follow capacity. No concentration is clipped or reset.
"""
from __future__ import annotations

import re
import numpy as np

from embryo import identity_next as native
from embryo import growing_identity_challenge as held


ARMS = ('native_no_birth', 'copy_birth', 'biased_birth')


def validate(cfg):
    if cfg['arms'] != list(ARMS) or cfg['segments'] != [200., 225., 300.]:
        raise ValueError('The fixed three-arm later-birth comparison is required')
    if cfg['readout_times'] != [225., 250., 300.] or cfg['readout_window'] != 10. or cfg['sample_interval'] != 1.:
        raise ValueError('The pre-birth and two late windows are fixed')
    if cfg['division_fractions'] != [.45, .55] or cfg['biased_gene_amount_left'] != [.35, .55, .45]:
        raise ValueError('Exactly one predeclared opposing G/N amount partition is required')


def source_checkpoint(data):
    """Recover the original accepted200 checkpoint, before adding marker200.

    The sealed source's phase0 metadata already includes a newly added200
    origin. Its explicit checkpoint metadata instead preserves the inherited
    native source without overwriting a measurement origin at this transfer.
    """
    if float(data['checkpoint_time']) != 200.:
        raise ValueError('Only the exact original time200 checkpoint is allowed')
    state = np.asarray(data['checkpoint_state']).copy()
    accepted = np.asarray(data['checkpoint_accepted_state']).copy()
    if not np.array_equal(state, accepted) or not np.array_equal(state, data['phase0_internal_state'][0]):
        raise ValueError('Source accepted, checkpoint and phase-start states disagree')
    meta = {}
    for name, value in data.items():
        if name.startswith('checkpoint_'):
            key = name[len('checkpoint_'):]
            if key in held.META_KEYS or key in ('challenge_parent_index', 'replay_index') or native._amount_key(key):
                meta[key] = np.asarray(value).copy()
    native.validate_checkpoint(state, meta)
    if any(key in meta for key in ('marker_amount200', 'production_origin200', 'marker_amount225', 'production_origin225')):
        raise ValueError('The original source must precede new assay marker origins')
    return dict(time=200., state=state, accepted_state=accepted, meta=meta)


def divide_amounts(cfg, state, meta):
    """Partition every inherited gene amount by its own declared fraction.

    Cumulative G/N concentration quadratures copy their ancestral offsets;
    only wholly post-event windows are later differenced. ERK is an activity
    fraction and copies unchanged. No old source, counter or marker is lost.
    """
    n = native.validate_checkpoint(state, meta)
    f = np.asarray(cfg['division_fractions'], float)
    left = np.asarray(cfg['biased_gene_amount_left'], float)
    if not np.array_equal(f, [.45, .55]) or not np.array_equal(left, [.35, .55, .45]):
        raise ValueError('The fixed positive conservative partition is required')
    gene = np.tile(np.stack([left, 1-left]), (n, 1)); ff = np.tile(f, n)
    s, d = held.slices(n), held.slices(2*n)
    out = np.empty(32*n, dtype=np.result_type(state, float))
    x = np.repeat(np.asarray(state)[s['x']].reshape(n, 4), 2, axis=0)
    x[:, :3] *= gene/ff[:, None]
    out[d['x']] = x.ravel()
    for key, width in (('F', 1), ('quad', 2)):
        out[d[key]] = np.repeat(np.asarray(state)[s[key]].reshape(n, width), 2, axis=0).ravel()
    for key in ('production', 'degradation'):
        out[d[key]] = (np.repeat(np.asarray(state)[s[key]].reshape(n, 3), 2, axis=0)*gene).ravel()
    for key in ('F_production', 'F_degradation', 'transport'):
        out[d[key]] = np.repeat(np.asarray(state)[s[key]], 2)*ff
    children = {}
    for key, value in meta.items():
        value = np.asarray(value)
        if native._amount_key(key):
            children[key] = np.repeat(value, 2, axis=0)*(ff if key == 'F_origin' else gene)
        elif key == 'capacities': children[key] = np.repeat(value, 2)*ff
        elif key == 'parent_index': children[key] = np.repeat(np.arange(n, dtype=np.int64), 2)
        elif key == 'generation': children[key] = np.repeat(value, 2)+1
        elif key == 'path': children[key] = np.asarray([str(path)+str(bit) for path in value for bit in range(2)])
        else: children[key] = np.repeat(value, 2, axis=0)
    native.validate_checkpoint(out, children)
    if not np.isfinite(out).all() or np.any(out[:5*2*n] < 0):
        raise FloatingPointError('The partition must stay positive without clipping')
    return out, children


def phase_meta(data, phase):
    p = f'phase{phase}_'
    return {name[len(p):]: np.asarray(value).copy() for name, value in data.items()
            if name.startswith(p) and (name[len(p):] in held.META_KEYS
                or name[len(p):] in ('challenge_parent_index', 'replay_index')
                or native._amount_key(name[len(p):]))}


def solve_case(cfg, source, task, *, probe=False):
    """Two existing native integrations separated by the one explicit map."""
    validate(cfg); arm = task['arm']
    if arm not in ARMS: raise ValueError('Undeclared partition arm')
    common = dict(context=task['context'], solver=task['solver'],
                  target_parent=int(task['target_parent']), sample_interval=cfg['sample_interval'],
                  readout_window=cfg['readout_window'], probe=probe)
    first, da = native.solve_extension(cfg, source, segments=[200., 225.],
        readout_times=[225.], marker_times=[200.], **common)
    before = np.asarray(first['phase0_internal_state'][-1]).copy(); bm = phase_meta(first, 0)
    if arm == 'native_no_birth': after, am = before.copy(), held.meta_copy(bm)
    elif arm == 'copy_birth': after, am = native.divide_concentrations(cfg, before, bm)
    else: after, am = divide_amounts(cfg, before, bm)
    second_source = dict(time=225., state=after, accepted_state=after.copy(), meta=am)
    second, db = native.solve_extension(cfg, second_source, segments=[225., 300.],
        readout_times=[250., 300.], marker_times=[225.], **common)
    out = dict(first); out['readout_times'] = np.asarray(cfg['readout_times'])
    out['arm'] = np.array(arm); out['origin'] = np.array(task['origin'])
    for name, value in second.items():
        match = re.match(r'(phase|boundary|w)([0-9]+)_(.*)', name)
        if match:
            stem, index, tail = match.groups()
            out[f'{stem}{int(index)+1}_{tail}'] = np.asarray(value).copy()
    # All second-leg readouts belong to the combined trajectory's second phase.
    out['w1_phase_index'] = np.array(1); out['w2_phase_index'] = np.array(1)
    out['boundary1_state_before'] = before.copy()
    out['boundary1_kind'] = np.array('identity' if arm == 'native_no_birth' else 'division')
    for key, value in bm.items(): out['boundary1_'+key+'_before'] = value.copy()
    old_eq = native.Equations(cfg, bm, task['context'])
    out['boundary1_signal_before'] = old_eq.signal(before, 225.)
    out['boundary1_natural_signal_before'] = old_eq.natural_signal(before)
    out['boundary1_capacity_fractions'] = np.array([1.] if arm == 'native_no_birth' else cfg['division_fractions'])
    out['boundary1_gene_amount_fractions'] = (np.ones((1, 3)) if arm == 'native_no_birth' else
        np.array([cfg['division_fractions']]*3).T if arm == 'copy_birth' else
        np.stack([cfg['biased_gene_amount_left'], 1-np.asarray(cfg['biased_gene_amount_left'])]))
    diagnostics = dict(segments=[dict(da['segments'][0], phase=0), dict(db['segments'][0], phase=1)])
    return out, diagnostics
