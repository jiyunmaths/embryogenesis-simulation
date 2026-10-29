"""Read-only diagnostics of the completed audit; never integrates or changes gates."""
from pathlib import Path
import hashlib
import json
from datetime import datetime, timezone

import numpy as np
from scipy.optimize import brentq


HERE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/online-regulation')
read = lambda path: json.loads(Path(path).read_text())


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    protocol = read(ROOT / 'protocol.json')
    summary = read(ROOT / 'summary.json')
    review = read(HERE / 'review.json')
    verified = {}
    for group in ('source_sha256', 'input_sha256'):
        for path, expected in protocol[group].items():
            actual = sha(path)
            assert actual == expected, path
            verified[path] = actual
    for result in summary['results']:
        for entry in result['files'].values():
            actual = sha(entry['path'])
            assert actual == entry['sha256'], entry['path']
            verified[entry['path']] = actual
    for name, path in (('protocol_sha256', ROOT / 'protocol.json'),
                       ('summary_sha256', ROOT / 'summary.json'),
                       ('review_source_sha256', HERE / 'review.py')):
        assert sha(path) == review[name]

    c = protocol['chemistry']
    x = brentq(lambda z: c['alpha'] / (1 + (z*z / (c['K']**2*(1+z*z)))**2) - z,
               1e-12, c['alpha'])
    gs = x / (1+x*x)
    xm = c['alpha'] / (1+(2*c['K'])**-4)

    def labels(values, low, high):
        N, G, _ = values
        return np.where((N > high*xm) & (G < gs), 1,
                        np.where((N < low*xm) & (G > gs), -1, 0))

    rows = []
    for result in review['results']:
        clock, start = result['clock'], result['start']
        j = ('near_uniform', 'patterned').index(start)
        path = Path(result['reference_file'])
        assert sha(path) == result['reference_sha256']
        verified[str(path)] = result['reference_sha256']
        reference = read(path)
        history = read(ROOT / clock / 'history.json')
        events = read(ROOT / clock / 'mechanical-events.json')
        family = {child: event['parent'] for event in events for child in event['children']}
        ancestors = [history[0]['ids'].index(family[cell]) for cell in history[-1]['ids']]
        discrepancies = []
        for a, b in zip(reference['Radau'], reference['BDF']):
            assert a['time'] == b['time'] and a['ids'] == b['ids']
            err = abs(np.log(np.array(a['concentrations']) / np.array(b['concentrations'])))
            species, cell = np.unravel_index(np.argmax(err), err.shape)
            discrepancies.append(dict(elapsed=a['time'], physical_time=history[0]['time']+a['time'],
                                      max_log=float(err[species, cell]), species=('N', 'G', 'F')[species],
                                      cell_id=a['ids'][cell], cells=len(a['ids'])))
        worst = max(discrepancies, key=lambda a: a['max_log'])
        assert np.isclose(worst['max_log'], result['solver_log'], rtol=1e-12, atol=1e-15)
        over = [a for a in discrepancies if a['max_log'] >= protocol['config']['limits']['solver_log']]
        retention = {}
        for low, high in ((.15, .85), (.2, .8), (.25, .75)):
            counts = []
            final_labels = []
            # Use both production substep paths and both independent reference solvers.
            for method in ('1', '2', 'Radau', 'BDF'):
                if method in ('1', '2'):
                    initial = np.array(history[0]['paths'][method]['concentrations'])[j]
                    final = np.array(history[-1]['paths'][method]['concentrations'])[j]
                else:
                    initial_row = next(a for a in reference[method] if a['time'] == 0)
                    final_row = next(a for a in reference[method] if a['time'] == protocol['config']['duration'])
                    assert initial_row['ids'] == history[0]['ids'] and final_row['ids'] == history[-1]['ids']
                    initial = np.array(initial_row['concentrations'])
                    final = np.array(final_row['concentrations'])
                initial_class = labels(initial, low, high)
                final_class = labels(final, low, high)
                mothers = initial_class[ancestors]
                counts.append(dict(method=method, initial_N_high=int((initial_class == 1).sum()),
                                   initial_G_high=int((initial_class == -1).sum()),
                                   initial_intermediate=int((initial_class == 0).sum()),
                                   final_N_high=int((final_class == 1).sum()),
                                   final_G_high=int((final_class == -1).sum()),
                                   final_intermediate=int((final_class == 0).sum()),
                                   retained_resolved_maternal_class=int(((mothers != 0) & (mothers == final_class)).sum()),
                                   resolved_maternal_comparisons=int((mothers != 0).sum())))
                final_labels.append(final_class)
            retention[f'{low:g}/{high:g}'] = dict(
                counts=counts, cellwise_final_labels_agree=all(np.array_equal(final_labels[0], a) for a in final_labels[1:]))
        rows.append(dict(clock=clock, start=start, registered_passed=result['passed'],
                         failed_gates=[k for k, v in result['checks'].items() if not v],
                         worst_solver_disagreement=worst,
                         first_saved_exceedance=min(over, key=lambda a: a['elapsed']) if over else None,
                         final_solver_disagreement=next(a for a in discrepancies if a['elapsed'] == 12),
                         profiles=retention, solver_discrepancy_series=discrepancies))
    out = dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),
               original_all_gates_passed=review['all_gates_passed'],
               review_sha256=sha(HERE / 'review.json'), diagnostic_source_sha256=sha(__file__),
               verified_sha256=verified, results=rows,
               interpretation='Saved-data diagnostics only; no new solves, changed gates, or causal diagnosis.')
    (HERE / 'diagnostics.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps(dict(verified_files=len(verified), results=[
        {k: v for k, v in a.items() if k != 'solver_discrepancy_series'} for a in rows]), indent=2))


if __name__ == '__main__':
    main()
