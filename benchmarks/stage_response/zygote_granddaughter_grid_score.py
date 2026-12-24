"""Score the declared 45.7% fraction on a completed and qualified refined history."""
import numpy as np

from embryo.reporting import write_json
from . import zygote_granddaughter_assay as A
from .zygote_granddaughter_grid import FOLDER, CASE, PROTOCOL, W


def run(folder=FOLDER, protocol=PROTOCOL):
    if not W.M.B.read(folder/'gate.json')['passed'] or not (folder/'geometry/complete.json').exists():
        raise ValueError('Scoring requires the t=38.55 core gate and a complete t=48 tissue')
    results = {}
    for name in ('primary', 'half_step'):
        row = A.evaluate(CASE, name, 'moving', [457], geometry_folder=folder/'geometry')
        results[name] = row['families']['457']
        write_json(folder/f'chemistry-{name}.json', row)
    a, b = results.values()
    if set(a) != set(b) or len(a) != 32:
        raise ValueError('Incomplete family pairs')
    disagreements = sorted(k for k in a if not np.array_equal(a[k]['member_retained'],b[k]['member_retained']))
    counts = {k:dict(retained_families=sum(int(r['retained']) for r in rows.values()),
                     retained_granddaughters=sum(int(np.sum(r['member_retained'][3:])) for r in rows.values()),
                     endpoint_G_high_granddaughters=sum(int(np.sum(r['granddaughter_end_G_high'])) for r in rows.values()),
                     failed_families=sorted(f for f,r in rows.items() if not r['retained']))
              for k,rows in results.items()}
    write_json(folder/'chemistry-comparison.json',dict(time=48, fraction=.457,counts=counts,
               member_disagreements=disagreements,protocol_sha256=W.M.B.sha(protocol)))
    if disagreements:
        raise ValueError('Chemical timesteps disagree on family retention')


if __name__=='__main__':
    run()
