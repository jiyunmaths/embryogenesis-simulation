"""Paired 45.7% replay to a specified passing regular observation of the width experiment."""
import argparse

import numpy as np

from . import zygote_granddaughter_saved_window as window
from .zygote_granddaughter_width import FOLDER, PROTOCOL
from embryo.reporting import write_json


def run(last):
    geo = FOLDER/'geometry'
    samples = [f'sample-{i:03}.npz' for i in range(last+1)]
    endpoint = samples[-1]
    with np.load(geo/endpoint) as z:
        time = float(z['time'])
        count = len(z['v'])
    events=[]
    for path in geo.glob('birth-*-1.npz'):
        with np.load(path) as z:
            if float(z['time']) <= time:
                events.append((float(z['time']),len(z['v']),path.name.split('-')[1]))
    parents = [a for _,_,a in sorted(events)]
    if len(set(parents))!=count-64 or len(events)!=count-64:
        raise ValueError('Partial geometry has an incomplete or duplicated abscission')
    rows=window.read_rows(geo,samples+[f'birth-{parent}-{i}.npz' for parent in parents for i in (0,1)])
    if rows[-1]['name'] != endpoint:
        raise ValueError('Last event was not covered by the regular observation')
    out=FOLDER/f'chemistry-through-{last:03}'
    for clock in ('primary','half_step'):
        window.replay_rows(clock, out, geo, rows, ticks=(457,), moments_to_score=(endpoint,),
                           births_expected=parents,regular_count=len(samples),protocol=PROTOCOL,
                           transferred_entry=True)
    window.compare(out)
    comparison=window.S.B.read(out/'comparison.json')
    if comparison['moments'][endpoint]['doses']['457']['member_exit_disagreements']:
        raise ValueError('Clock-sensitive member classifications')
    summary={}
    for clock in ('primary','half_step'):
        m=window.S.B.read(out/f'{clock}.json')['moments'][endpoint]
        dose=m['doses']['457']
        living=[(a,f['members'][a]) for f in dose['families'].values() for a in f['live_addresses']]
        grandchildren=[r for a,r in living if len(a)==7]
        summary[clock]=dict(time=time,families_retained=dose['retained'],granddaughters_born=len(grandchildren),
                            granddaughters_retained=sum(r['first_exit'] is None for r in grandchildren),
                            families_with_all_four=sum(len(f['live_addresses'])==4 for f in dose['families'].values()),
                            failed_families=dose['failed'])
    write_json(out/'retention.json',summary)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('last_sample_index',type=int)
    run(p.parse_args().last_sample_index)
