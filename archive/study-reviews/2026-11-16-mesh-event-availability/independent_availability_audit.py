"""Independent checks of saved-path availability, not a root certificate."""
import hashlib
import json
from pathlib import Path

import numpy as np
from embryo.contact_event_certification import screen_downward_event

HERE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-gap-midpoint-v1')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    recorded = json.loads((HERE / 'screen_saved_paths.json').read_text())
    prior = json.loads((ROOT / 'result.json').read_text())
    assertions = []
    rows = []
    sampled_min = float('inf')
    for entry in recorded['cases']:
        name = entry['case']
        path = ROOT / (name + '.npz')
        digest = sha(path)
        with np.load(path, allow_pickle=False) as data:
            times = data['time']; endpoint = data['reaction']; midpoint = data['mid_reaction']
            count = len(times) - 1
            statuses = [screen_downward_event(lambda _: float('nan'), float(a), float(b), None)
                        for a, b in zip(times[:-1], times[1:])]
            ok = (digest == entry['sha256'] == prior['cases'][name]['sha256']
                  and count == len(midpoint) == entry['steps'] == entry['unresolved']
                  and len(endpoint) == len(times) and np.all(np.diff(times) > 0)
                  and np.isfinite(endpoint).all() and np.isfinite(midpoint).all()
                  and float(endpoint.min()) == entry['endpoint_min']
                  and float(midpoint.min()) == entry['midpoint_min']
                  and all(s.status == 'unresolved' and s.reason == 'no validated interval enclosure' for s in statuses))
            sampled_min = min(sampled_min, float(endpoint.min()), float(midpoint.min()))
            rows.append({'case': name, 'sha256': digest, 'steps': count, 'passed': bool(ok)})
            assertions.append(ok)
    count = sum(r['steps'] for r in rows)
    assertions += [len(rows) == 12, count == 1792 == recorded['total_steps'] == recorded['unresolved'],
                   sampled_min == recorded['sampled_minimum']]
    y0, ym, y1 = recorded['sampling_counterexample']['samples']
    def quad(u): return y0*2*(u-.5)*(u-1)-4*ym*u*(u-1)+y1*2*u*(u-.5)
    def bump(u): return u*u*(u-.5)**2*(u-1)**2
    coeff = (quad(.25)+1)/bump(.25)
    def hidden(u): return quad(u)-coeff*bump(u)
    assertions.append(all(abs(hidden(u)-v)<1e-12 for u,v in ((0,y0),(.5,ym),(1,y1)))
                      and hidden(.25)<0 and hidden(.25)==recorded['sampling_counterexample']['hidden_quarter'])
    helper = Path('embryo/contact_event_certification.py').resolve()
    result = {'passed': bool(all(assertions)), 'case_count': len(rows), 'interval_count': count,
              'sampled_minimum': sampled_min, 'cases': rows,
              'sha256': {'this_audit':sha(__file__), 'availability_script':sha(HERE/'screen_saved_paths.py'),
                         'availability_result':sha(HERE/'screen_saved_paths.json'), 'helper':sha(helper),
                         'producer_result':sha(ROOT/'result.json')},
              'conclusion':'No interval has a supplied validated continuous enclosure. The smooth scalar counterexample illustrates a sampling limitation and is not a mechanics solution. Positive sampled reactions do not certify absence of intermediate events.'}
    (HERE/'independent-availability-audit.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'passed':result['passed'], 'cases':len(rows), 'intervals':count, 'sampled_minimum':sampled_min}))
    if not result['passed']: raise SystemExit(1)


if __name__ == '__main__': main()
