"""Independent event-graph reconstruction plus concentration/budget audit.

Reuses the archived independent concentration equations, not production dynamics.
"""
from pathlib import Path
import argparse,importlib.util,json,time,hashlib
from datetime import datetime,timezone
from concurrent.futures import ProcessPoolExecutor
import numpy as np

OLD=Path(__file__).resolve().parents[1]/'2026-10-28-extracellular-geometry-replay/review.py'
spec=importlib.util.spec_from_file_location('previous_independent_replay_audit',OLD)
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
read=old.read;sha=old.sha;error=old.error
PreviousGeometry=old.IndependentGeometry


class IndependentEventGeometry(PreviousGeometry):
    def __init__(self,p,job):
        super().__init__(p,job)
        rows=read(p['sources'][job['clock']]['rows']);rows=[r for r in rows if r['time']<=self.origin+p['config']['duration']+1e-9]
        chosen=rows[::job['stride']]
        if chosen[-1]['time']!=rows[-1]['time']:chosen.append(rows[-1])
        sides=read(p['sources'][job['clock']]['sides']);assert len(sides)==len(self.events)
        self.by_ids={}
        for j in range(len(self.events)+1):
            first=chosen[0] if j==0 else sides[j-1]['after']
            last=chosen[-1] if j==len(self.events) else sides[j]['before']
            part=[first]+[r for r in chosen if first['time']+1e-9<r['time']<last['time']-1e-9]+[last]
            matrices=[];times=[]
            for r in part:
                assert r['ids']==first['ids'];v=np.asarray(r['volumes']);d=np.asarray(r['delta'])
                g=v[:,None]*d;np.fill_diagonal(g,0)
                assert abs(v@d).max()<1e-10 and abs(d.sum(1)).max()<1e-10 and abs(g-g.T).max()<1e-10 and np.all(g>=0)
                matrices.append((g+g.T)/2);times.append(r['time']-self.origin)
            self.by_ids[tuple(first['ids'])]=(np.array(times),np.array(matrices))
        for e,record in zip(self.events,sides):
            assert record['time']==e['time'] and record['parent']==e['parent']
            for side in ('before','after'):
                assert record[side]['ids']==e['ids_'+side]
                assert record[side]['volumes']==e['volumes_'+side]

    def sample(self,t,ids):
        v,g,q,C=super().sample(t,ids)
        if not self.frozen:
            ts,matrices=self.by_ids[tuple(ids)]
            assert ts[0]-1e-9<=t<=ts[-1]+1e-9
            g=np.array([np.interp(t,ts,x) for x in matrices.reshape(len(ts),-1).T]).reshape(len(ids),len(ids))
        return v,g,q,C


old.IndependentGeometry=IndependentEventGeometry
def inspect(args):return old.inspect(args)


def main(root,output):
    root=Path(root);p=read(root/'protocol.json');s=read(root/'summary.json');began=time.monotonic()
    for group in ('source_sha256','input_sha256'):
        for f,h in p[group].items():assert sha(f)==h,f
    assert sha(root/'protocol.json')==s['protocol_sha256']
    parent=Path(p['geometry_parent']);gp=read(parent/'geometry-protocol.json');gs=read(parent/'geometry-summary.json')
    assert gs['passed'] and gs['protocol_sha256']==sha(parent/'geometry-protocol.json')
    for clock,rec in gs['results'].items():
        assert rec['passed'] and rec['observer_prefix_passed'] and rec['full_endpoint_bitwise_equal']
        assert rec['matched_old_observations']==41 and rec['events']==16 and rec['observations']==161
        for f in rec['files'].values():assert sha(f['path'])==f['sha256']
        now=read(p['sources'][clock]['rows']);before=read(gp['sources'][clock]['history.json'])[:41]
        for x,y in zip(now[::4],before):
            for key in ('time','ids','volumes','centers','delta','chemistry','polarity'):assert x[key]==y[key]
        assert read(p['sources'][clock]['events'])==read(gp['sources'][clock]['events.json'])
    with ProcessPoolExecutor(4) as pool:rows=list(pool.map(inspect,[(str(root),x) for x in s['results']]))
    checks=[];diagnostics=[]
    def values(key):return np.load(root/key/'Radau.npz')['common_leaf']
    for start in ('near_uniform','patterned'):
        for arm in ('moving','division_only'):
            err=error(values(f'fine_{start}_{arm}'),values(f'refined_{start}_{arm}'))
            checks.append(dict(kind='source_clock',start=start,arm=arm,max_log=err,passed=err<p['config']['limits']['source_clock_log']))
        a=values(f'refined_{start}_moving');b=values(f'refined_{start}_moving_s2');d=values(f'refined_{start}_moving_s4')
        err=error(a,b);checks.append(dict(kind='snapshot_0075_015',start=start,max_log=err,passed=err<p['config']['limits']['snapshot_log']))
        former=np.load(Path(p['original_replay'])/f'refined_{start}_moving/Radau.npz')['common_leaf'];control=values(f'refined_{start}_division_only')
        diagnostics.append(dict(start=start,snapshot_015_03=error(b,d),event_graph_effect_at_03=error(d,former),
            moving_vs_division_only=error(a,control),final_moving_vs_division_only=error(a[-1],control[-1])))
    assert checks==s['comparisons'] and diagnostics==s['diagnostics']
    result=dict(saved_data_consistent=True,geometry_reproduced=True,all_gates_passed=all(x['passed'] for x in rows+checks),
        reviewed_utc=datetime.now(timezone.utc).isoformat(),results=rows,comparisons=checks,diagnostics=diagnostics,
        independent_histories=[1101],new_histories=0,protocol_sha256=sha(root/'protocol.json'),summary_sha256=sha(root/'summary.json'),
        review_source_sha256=sha(__file__),archived_review_source_sha256=sha(OLD),seconds=time.monotonic()-began)
    Path(output).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='results'},indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',default='/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-geometry-refinement/chemistry');parser.add_argument('--output',default=str(Path(__file__).with_name('review.json')))
    args=parser.parse_args();main(args.root,args.output)
