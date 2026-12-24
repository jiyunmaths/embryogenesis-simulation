"""Reconstruct a prescribed-ligand marker replay for the partial-sham cutoff."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from embryo.regulation import RegulatoryNetwork
from embryo.reporting import write_json
from . import zygote_partial_sham_ligand as partial


S = partial.S
OUTPUT = partial.OUTPUT.with_name('zygote-partial-sham-two-variable-v1')
PROTOCOL = S.B.REPO/'docs/zygote_partial_sham_two_variable_protocol.md'
VARIANTS = ('primary', 'half_step')
MODES = ('455', '456', '455_fold_floor', '455_no_dilution')
DOSES = np.array([.455, .456, .455, .455])[:, None]


class CaptureSham:
    """Record cell volumes, untreated ligand and the actual withdrawal state."""

    def __init__(self):
        self.epochs = []
        self.withdrawal = None

    def prepare(self, initial, levels, names, targets, chemistry):
        self.targets = {addr: (f'{side}_{addr}', arm, sham)
                        for arm, side, addr, origin, sham in targets if origin == 1}
        if len(self.targets) != 32:
            raise ValueError('Require 32 distinct N-origin families')
        self.chemistry = chemistry
        return initial, levels, names

    def route(self, live):
        self.live = list(live)
        self.shams = [self.targets[a[:5]][2] for a in live]
        self.epochs.append((self.live, []))
        empty = np.empty(0, dtype=int)
        return empty, empty, empty

    def observe(self, amounts, volumes, time):
        ligand = amounts[2, np.arange(len(volumes)), self.shams]/(self.chemistry['eta']*volumes)
        self.epochs[-1][1].append((time, volumes.copy(), ligand))

    def check_withdrawal(self, amounts):
        if self.withdrawal is not None or any(len(a) != 5 for a in self.live):
            raise ValueError('Expected one withdrawal with all mothers present')
        self.withdrawal = amounts[:2, np.arange(len(self.live)),
                                  [self.targets[a][1] for a in self.live]].copy()

    def finish(self, native, readouts):
        check = partial.audit_ordinary(native['case'], native['variant'], native, readouts)
        if (self.withdrawal is None or any(check['disagreements'].values())
                or check.get('max_log_all_ordinary_and_sham', 0.) >= 1e-10
                or native['audit']['ligand_budget'] >= 1e-8):
            raise ValueError('Failed to recover the archived sham inputs')
        return check


def lower_fold(alpha, K):
    # Differentiate S^4 = K^4 (alpha/N - 1) (1 + N^2)^2 along the equilibria.
    roots = np.roots([4, -3*alpha, 0, alpha])
    valid = sorted(x.real for x in roots if abs(x.imag)<1e-12 and 0<x.real<alpha)
    if len(valid) != 2:
        raise ValueError('Expected two fixed-input folds')
    return K*((alpha/valid[0]-1)*(1+valid[0]**2)**2)**.25


def rk4_step(amounts, va, vb, fa, fb, h, chemistry):
    vm, fm = .5*(va+vb), .5*(fa+fb)
    a = S.marker_derivatives(amounts, va, fa, chemistry)
    b = S.marker_derivatives(amounts+.5*h*a, vm, fm, chemistry)
    c = S.marker_derivatives(amounts+.5*h*b, vm, fm, chemistry)
    d = S.marker_derivatives(amounts+h*c, vb, fb, chemistry)
    return amounts+(h/6)*(a+2*b+2*c+d)


def marker_replay(capture, events):
    c = capture.chemistry
    fold = lower_fold(c['alpha'], c['K'])
    model = RegulatoryNetwork(np.eye(1), **{k:c[k] for k in S.B.CHEM_KEYS})
    n_cut = S.B.A.PRIMARY[0]*model.alpha/(1+(2*model.K)**-4)
    g_cut = model.uniform()[1]
    dims = (len(MODES), 96)
    minimum = np.full(dims, np.inf)
    ligand_min = np.full(dims, np.inf)
    first_exit = np.full(dims, np.inf)
    records = np.full((*dims, 2), np.nan)
    ordering_error = 0.

    def score(interval_state, volumes, ligand, slots, time):
        nonlocal ordering_error
        n, g = interval_state/volumes
        margin = np.minimum(1-n/n_cut, g/g_cut-1)
        minimum[:, slots] = np.minimum(minimum[:, slots], margin)
        ligand_min[:, slots] = np.minimum(ligand_min[:, slots], ligand)
        first_exit[:, slots] = np.where((margin<=0)&np.isinf(first_exit[:, slots]), time,
                                        first_exit[:, slots])
        records[:, slots] = np.stack((n, g), axis=-1)
        ordering_error = max(ordering_error, float((n[1]-n[0]).max()),
                             float((g[0]-g[1]).max()))

    data = {}
    concentrations = None
    seen = set()
    for index, (live, rows) in enumerate(capture.epochs):
        if not rows:
            continue
        times, volumes, sham = map(np.asarray, zip(*rows, strict=True))
        data[f'times_{index}'] = times
        data[f'addresses_{index}'] = np.array(live)
        data[f'volumes_{index}'] = volumes
        data[f'ligand_{index}'] = sham
        if not np.all(np.diff(times)>0.) or np.min(volumes)<=0. or np.min(sham)<=0.:
            raise ValueError('Invalid captured tissue trajectory')
        slots = [S.address_slot(a) for a in live]
        seen.update(slots)
        if concentrations is None:
            if abs(times[0]-S.WITHDRAW)>1e-10 or len(live)!=32:
                raise ValueError('Missing withdrawal row')
            concentrations = capture.withdrawal[:, None, :]/volumes[0]
        effective_v = np.repeat(volumes[:, None, :], len(MODES), axis=1)
        effective_v[:, MODES.index('455_no_dilution')] = 1.
        sensed = sham[:, None, :]*DOSES
        floor = MODES.index('455_fold_floor')
        sensed[:, floor] = np.maximum(sensed[:, floor], fold)
        state = concentrations*effective_v[0]
        score(state, effective_v[0], sensed[0], slots, times[0])
        for k, width in enumerate(np.diff(times)):
            va, vb = effective_v[k:k+2]
            fa, fb = sensed[k:k+2]
            state = rk4_step(state, va, (va+vb)*.5, fa, (fa+fb)*.5, width*.5, c)
            score(state, (va+vb)*.5, (fa+fb)*.5, slots, times[k]+width*.5)
            state = rk4_step(state, (va+vb)*.5, vb, (fa+fb)*.5, fb, width*.5, c)
            score(state, vb, fb, slots, times[k+1])
        if not np.isfinite(state).all() or np.min(state)<=0.:
            raise FloatingPointError('Nonpositive or nonfinite marker amount')
        if index == len(events):
            if abs(times[-1]-S.END)>1e-10:
                raise ValueError('Incomplete final epoch')
            continue
        event = events[index]
        next_live, next_rows = capture.epochs[index+1]
        transfer = np.asarray(event['transfer'])
        if (abs(times[-1]-event['time'])>1e-10 or abs(next_rows[0][0]-event['time'])>1e-10
                or len(next_live)!=len(live)+1):
            raise ValueError('Lineage clocks differ at division')
        np.testing.assert_allclose(transfer.sum(0), 1., atol=1e-12, rtol=0.)
        # Birth uses the actual concentrations and amount transfer in all arms.
        concentrations = (((state/effective_v[-1])*volumes[-1])@transfer.T)/next_rows[0][1]

    if len(seen) != 96 or not np.isfinite(minimum).all():
        raise ValueError('Missing mother or daughter trajectory')
    data['withdrawal_amounts'] = capture.withdrawal
    families = {}
    for addr, (key, _, _) in capture.targets.items():
        addresses = (addr, addr+'0', addr+'1')
        ix = [S.address_slot(a) for a in addresses]
        families[key] = {mode:dict(
            retained_by_member=minimum[i, ix]>0, min_band_margin=minimum[i, ix],
            minimum_sensed_ligand=ligand_min[i, ix], last_NG=records[i, ix],
            first_exit=[None if np.isinf(t) else t for t in first_exit[i, ix]])
            for i, mode in enumerate(MODES)}
    return families, data, fold, ordering_error


def compare(families, prior):
    differences = {}
    for dose in MODES[:2]:
        mismatches = []
        exit_errors = []
        endpoint_errors = []
        for key, modes in families.items():
            row, reference = modes[dose], prior[key][dose]
            for i, (seen, expected) in enumerate(zip(row['retained_by_member'],
                                                  reference['retained_by_member'], strict=True)):
                if seen != expected:
                    mismatches.append((key, i))
                elif not seen:
                    exit_errors.append(abs(row['first_exit'][i]-reference['first_exit'][i]))
            endpoint_errors.append(S.maxlog(np.asarray(row['last_NG']), np.asarray(reference['last_NG'])))
        differences[dose] = dict(mismatches=mismatches, max_first_exit_error=max(exit_errors, default=0.),
                                 max_last_marker_log_error=max(endpoint_errors))
    return differences


def run(case, output):
    results = {}
    for variant in VARIANTS:
        folder = output/case/variant
        folder.mkdir(parents=True, exist_ok=True)
        capture = CaptureSham()
        source_check = S.replay(case, variant, folder, dose_study=capture)
        with np.load(S.ROOT/case/'moving-latest.npz') as source:
            events = S.B.json.loads(str(source['reg_metadata']))['events']
        families, inputs, fold, ordering_error = marker_replay(capture, events)
        np.savez_compressed(folder/'inputs.npz', **inputs)
        prior_path = partial.OUTPUT/case/variant/'confirm.json'
        comparisons = compare(families, S.B.read(prior_path)['families'])
        counts = {mode:dict(families=sum(np.all(row[mode]['retained_by_member']) for row in families.values()),
                            daughters=sum(sum(row[mode]['retained_by_member'][1:]) for row in families.values()))
                  for mode in MODES}
        report = dict(case=case, variant=variant, folds=dict(lower=fold), ordering_error=ordering_error,
                      compared_with=prior_path.as_posix(), compared_sha256=S.B.sha(prior_path),
                      comparisons=comparisons, counts=counts, source_check=source_check,
                      families=families)
        write_json(folder/'assessment.json', report)
        results[variant] = dict(counts=counts, comparisons=comparisons)
        print(case, variant, counts, comparisons, flush=True)
    return case, results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    write_json(args.output/'registration.json', dict(cases=S.CASES, variants=VARIANTS, modes=MODES,
               primary_fractions=[.455, .456], end=S.END, entry=S.WITHDRAW,
               protocol_sha256=S.B.sha(PROTOCOL), code_sha256=S.B.sha(Path(__file__))))
    with ProcessPoolExecutor(max_workers=2) as executor:
        results = dict(executor.map(run, S.CASES, (args.output,)*len(S.CASES)))
    write_json(args.output/'comparison.json', results)


if __name__ == '__main__':
    main()
