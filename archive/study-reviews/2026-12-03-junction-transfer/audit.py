"""Recompute summary errors and track identity directly from the raw masks."""
import argparse
import json
import numpy as np
from forecast import HERE,record,digest
from score import frame, SHORT,LONG,CLOCK
from test_movie import track

def main(raw):
    p=json.loads((HERE/'forecast.json').read_text());s=json.loads((HERE/'scores.json').read_text())
    assert s['forecast_sha256']==digest(HERE/'forecast.json')==json.loads((HERE/'receipt.json').read_text())['forecast_sha256']
    obs={r['index']:r for r in s['observations']}; summary={}
    for k,c in p['cases'].items():
        for mode in ('camera','tissue'):
            for window,times in [('short',SHORT),('long',LONG)]:
                w=s['scores'][mode][k]['windows'][window]
                for arm,fit in [('junction',c['junction']['192-BDF']),('linear',c['linear']),('constant',c['constant'])]:
                    for i in (0,1):
                        errors=[]
                        for t in times:
                            val=obs[t]['groups'][mode][k]['volumes'][i]
                            if val is not None: errors.append(abs(fit['volumes'][p['minute'].index(t)][i]-val)/(t-1))
                        expected=w['models'][arm]['mean_abs_rate_error'][i]
                        if errors: assert abs(sum(errors)/len(errors)-expected)<1e-12
                        else: assert expected is None
    # Direct spatial continuity from the last paired early image. No intervening rank assumptions.
    base=frame(raw,5)
    for t in (30,*LONG):
        cur=frame(raw,t);rows={}
        for k in p['cases']:
            for mode in ('camera','tissue'):
                a=base['labels'][k];b=cur['labels'][k]
                shift=np.rint((cur['center']-base['center'])/cur['spacing']).astype(int) if mode=='tissue' else np.zeros(3,int)
                links=track.matching(a,b,shift,cur['spacing'])['pairs']
                bycell=[]
                for i,r in enumerate(obs[5]['groups'][mode][k]['ranks']):
                    q=[dict(rank=l['j'],overlap_smaller=l['overlap_smaller'],iou=l['iou']) for l in links if l['i']==r and l['unique']]
                    bycell.append(q)
                rows[mode+'_'+k]=dict(n_enclosed=int(b.max()),direct_from_5=bycell)
        summary[t]=rows
    record(HERE/'audit.json',dict(score_sha256=digest(HERE/'scores.json'),rate_errors_reproduced=True,
                                direct_tracking=summary,public_TIFFs=len(obs),new_TIFFs=len(SHORT)+len(LONG)))
if __name__=='__main__':
    from pathlib import Path
    p=argparse.ArgumentParser();p.add_argument('raw',type=Path);main(p.parse_args().raw)
