"""Read the prespecified public frames after verifying the forecast receipt."""
import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import sys
import numpy as np
import tifffile
from forecast import HERE, PREV, digest, record
sys.path.insert(0,str(PREV))
from test_movie import track, trace, FIRST

OLD='20201124_052453_04'
NEXT='20201124_055453_03'
SHORT=(2.5,4.5)
LONG=(31,33,35)
CLOCK=(0,1,2,2.5,3,4,4.5,5,30,31,33,35)
BASE='https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/193/S-BIAD1193/Files/SchliffkaF_1/Lightsheet_full_volume_timelapses/201123_e4/'

def frame(raw,m):
    b=OLD if m<30 else NEXT
    index=int(1+6*(m if b==OLD else m-30))
    name=f't{index:04d}_Channel_1.tif'
    if index==1: path=FIRST/(b+'__'+name)
    elif m in (*SHORT,*LONG): path=raw/(b+'__'+name)
    else: path=track.BASE/'blastocyst-independent-pocket-forecast-v1/e4'/name
    xml=ET.parse(FIRST/(b+'__companion.ome')).getroot()
    pix=xml.find('.//{*}Pixels')
    assert int(pix.get('SizeT'))==31 and int(pix.get('SizeZ'))==41
    assert pix.get('TimeIncrementUnit')=='s' and float(pix.get('TimeIncrement'))==10
    assert all(pix.get('PhysicalSize'+a+'Unit')=='µm' for a in 'ZYX')
    s=np.array([float(pix.get('PhysicalSize'+a)) for a in 'ZYX'])*[1,track.BLOCK,track.BLOCK]
    uid=pix.find(f"{{*}}TiffData[@FirstT='{index-1}']/{{*}}UUID")
    assert uid.get('FileName').replace(' ','_')==name and path.stat().st_size==85992984
    with tifffile.TiffFile(path) as t:
        embed=ET.fromstring(t.pages[0].description)
        assert embed.get('UUID')==uid.text.strip() and embed.find('{*}BinaryOnly').get('UUID')==xml.get('UUID')
        assert len(t.pages)==41 and all(p.shape==(1024,1024) for p in t.pages)
        sig=np.stack([track.preprocess_plane(p.asarray()).astype('f4') for p in t.pages])
    ctr,_=track.cortex_geometry_um(sig,*s[::-1])
    return dict(index=m,center=np.array(ctr[::-1]),spacing=s,labels={str(k):track.ranked_components(sig,k,s.prod()) for k in track.THRESHOLDS},
                source=BASE+b+'/'+name,sha256=digest(path),uuid=uid.text.strip())

def main(raw):
    p=HERE/'forecast.json'; h=digest(p)
    assert json.loads((HERE/'receipt.json').read_text())['forecast_sha256']==h
    pred=json.loads(p.read_text())
    fr=trace(frame(raw,m) for m in CLOCK)
    scores={}
    for reg in ('camera','tissue'):
        scores[reg]={}
        for k,case in pred['cases'].items():
            obs=np.array([r['groups'][reg][k]['volumes'] for r in fr],dtype=float)
            np.testing.assert_array_equal(obs[:2],[case['initial'],case['origin']])
            windows={}
            for name,mins in [('short',SHORT),('long',LONG)]:
                ix=[CLOCK.index(m) for m in mins]
                valid=np.isfinite(obs[ix]);pair=valid.all(axis=1)
                dt=(np.array(mins)-1)[:,None]
                rates=(obs[ix]-obs[1])/dt
                nullable=lambda a:[None if not np.isfinite(x) else float(x) for x in a]
                z=dict(minutes=mins,n_per_pocket=valid.sum(axis=0).tolist(),n_paired=int(pair.sum()),observed_rates=[nullable(x) for x in rates],models={})
                for arm,fit in [('junction',case['junction']['192-BDF']),('constant',case['constant']),('linear',case['linear'])]:
                    vs=np.array(fit['volumes'])[[pred['minute'].index(m) for m in mins]]
                    r=(vs-obs[1])/dt
                    err=abs(r-rates)
                    z['models'][arm]=dict(rate_predictions=r.tolist(),
                        mean_abs_rate_error=[float(col[np.isfinite(col)].mean()) if np.isfinite(col).any() else None for col in err.T],
                        paired_mean_abs_rate_error=float(err[pair].mean()) if pair.any() else None,
                        mean_abs_volume_error=[float(v[mask].mean()) if mask.any() else None for v,mask in zip(np.abs(vs-obs[ix]).T,valid.T)])
                windows[name]=z
            rank=np.sign(obs[:,0]-obs[:,1])
            j=next((i for i in range(1,len(rank)-1) if rank[i-1]==1 and rank[i]==rank[i+1]==-1),None)
            last=max(m for m,s in zip(CLOCK,rank) if np.isfinite(s))
            intervals={} if j is None else {arm:min((max(0,CLOCK[j-1]-e['minute'],e['minute']-CLOCK[j]) for e in f['rank_events'] if e['leader']=='B'),default=None) for arm,f in [('junction',case['junction']['192-BDF']),('constant',case['constant']),('linear',case['linear'])]}
            scores[reg][k]=dict(windows=windows,last_paired_min=last,observed_confirmed_bracket=None if j is None else [CLOCK[j-1],CLOCK[j]],
                                   crossing_bracket_errors_min=intervals)
    record(HERE/'scores.json',dict(forecast_sha256=h,observations=fr,scores=scores))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('raw',type=Path);main(p.parse_args().raw)
