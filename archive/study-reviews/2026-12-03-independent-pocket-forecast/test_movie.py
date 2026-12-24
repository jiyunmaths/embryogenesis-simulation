"""Lock an early-only hydraulic forecast, then score both pockets in new stacks."""
import argparse
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy.integrate import solve_ivp
from scipy.ndimage import center_of_mass
import tifffile

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parents[2]),str(HERE.parent/'2026-12-02-e2-pocket-tracking')]
import track
from benchmarks.blastocyst_power_network import J_PUMP, pv_laws

LOCK='61e440892103a2dcca8b357299fbc6fe1c09bb07fb4624bee6400ce3040b4390'
OLD='af47d9ea8aad62fa995877cde7960e6a8799cb9623834f0885d12470d4b04d51'
BURST='20201124_052453_04'
FIRST=track.STAGE5/'evaluation_raw/november_lightsheet/201123_e4'
ENDPOINTS=(13,19,25,31)
METHODS=('tissue','camera')
URL='https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/193/S-BIAD1193/Files/SchliffkaF_1/Lightsheet_full_volume_timelapses/201123_e4/'+BURST
OME=FIRST/(BURST+'__companion.ome')
FIT=HERE.parent/'2026-12-02-e2-drainage/predictions.json'


def write_new(path,obj):
    data=json.dumps(obj,indent=2,allow_nan=False)+'\n'
    if path.exists():
        assert path.read_text()==data, 'Existing record differs'
    else:
        with path.open('x') as stream:
            stream.write(data)


def frame(index,raw):
    xml=ET.parse(OME).getroot()
    pix=xml.find('.//{*}Pixels')
    assert (int(pix.get('SizeT')),int(pix.get('SizeZ')),float(pix.get('TimeIncrement')),pix.get('TimeIncrementUnit'))==(31,41,10.,'s')
    assert all(pix.get('PhysicalSize'+k+'Unit')=='µm' for k in 'ZYX')
    spacing=np.array([float(pix.get('PhysicalSize'+k)) for k in 'ZYX'])*[1,track.BLOCK,track.BLOCK]
    name=f't{index:04d}_Channel_1.tif'
    uid=pix.find(f"{{*}}TiffData[@FirstT='{index-1}']/{{*}}UUID")
    path=FIRST/(BURST+'__'+name) if index==1 else raw/name
    assert path.stat().st_size==85_992_984, f'Incomplete public stack: {name}'
    assert uid.get('FileName').replace(' ','_')==name
    with tifffile.TiffFile(path) as tf:
        embedded=ET.fromstring(tf.pages[0].description)
        assert embedded.get('UUID')==uid.text.strip()
        assert embedded.find('{*}BinaryOnly').get('UUID')==xml.get('UUID')
        assert len(tf.pages)==41 and all(p.shape==(1024,1024) for p in tf.pages)
        signal=np.stack([track.preprocess_plane(p.asarray()).astype('float32') for p in tf.pages])
    ctr,_=track.cortex_geometry_um(signal,*spacing[::-1])
    labels={str(k):track.ranked_components(signal,k,np.prod(spacing)) for k in track.THRESHOLDS}
    return dict(index=index,center=np.array(ctr[::-1]),spacing=spacing,labels=labels,
                source=URL+'/'+name,sha256=track.digest(path),uuid=uid.text.strip())


def map_ids(old,new,ids,shift,spacing):
    pairs=track.matching(old,new,shift,spacing)['pairs']
    lookup={p['i']:p['j'] for p in pairs if p['unique']}
    return [lookup.get(i) for i in ids]


def trace(frames):
    previous=None
    out=[]
    for f in frames:
        groups={}
        ids={}
        for mode in METHODS:
            for k,labels in f['labels'].items():
                s=f['spacing']
                if previous is None:
                    ranks=map_ids(f['labels']['1.8'],labels,[1,2],np.zeros(3,int),s)
                else:
                    shift=np.rint((f['center']-previous['center'])/s).astype(int) if mode=='tissue' else np.zeros(3,int)
                    ranks=map_ids(previous['labels'][k],labels,prev_ids[mode,k],shift,s)
                ids[mode,k]=ranks
                counts=np.bincount(labels.ravel())
                centers=[(np.array(center_of_mass(labels==i))*s).tolist() if i else None for i in ranks]
                volumes=[float(counts[i]*np.prod(s)/1000) if i else None for i in ranks]
                group=dict(ranks=ranks,volumes=volumes,centers=centers)
                groups.setdefault(mode,{})[k]=group
        out.append({**{k:f[k] for k in ('index','source','uuid','sha256')},'groups':groups})
        previous,prev_ids=f,ids
    return out


def forecast(early, key="1.8", minutes=None, origin=1.):
    assert track.digest(FIT)==OLD
    fit=json.loads(FIT.read_text())
    arm,=[a for a in fit['records'] if a['score']['strict']]
    scale,pump,soft=arm['params']
    clock=fit['clock']
    read=lambda i: early[i]['groups']['tissue'][key]
    start=np.array(read(1)['volumes'])
    assert None not in read(0)['volumes'] and None not in start
    distance=np.linalg.norm(np.subtract(*read(1)['centers']))
    width=2*np.cbrt(3*min(start)*1000/(4*np.pi))
    # Model pressures in units of 50 Pa; use SI-to-pL/min conversion for flow.
    g=width/distance*(50e-9)**3/(12*.001)*50*60/1e-15
    def rhs(t,y):
        press,_,active,_=pv_laws(y[:2],np.array([2.,2.*soft]))
        sources=active*J_PUMP*np.array([1.,pump])/clock
        flow=g*scale*y[0]/start[0]*(press[0]-press[1])
        return [sources[0]-flow,sources[1]+flow,*sources,flow]
    def event(t,y):
        return y[1]-y[0]
    mins=(np.array(ENDPOINTS)-1)/6 if minutes is None else np.asarray(minutes,dtype=float)
    fits={}
    for method in ('Radau','DOP853'):
        sol=solve_ivp(rhs,(origin,origin+max(30.,max(mins)-origin)),[*start,0.,0.,0.],method=method,rtol=1e-9,atol=1e-11,
                      dense_output=True,events=event,max_step=.5)
        assert sol.success and np.min(sol.y[:2])>0
        flows=np.array([sol.y[2]-sol.y[4],sol.y[3]+sol.y[4]])
        budget=float(np.max(abs(sol.y[:2]-start[:,None]-flows)))
        assert budget<1e-7
        fits[method]=dict(readings=sol.sol(mins)[:2].T.tolist(),events_min=sol.t_events[0].tolist(),budget_pL=budget)
    np.testing.assert_allclose(fits['Radau']['readings'],fits['DOP853']['readings'],rtol=0,atol=1e-6)
    np.testing.assert_allclose(fits['Radau']['events_min'],fits['DOP853']['events_min'],rtol=0,atol=1e-5)
    slope=(start-np.array(read(0)['volumes']))/origin
    crossing=(origin+(start[0]-start[1])/(slope[1]-slope[0])) if slope[1]>slope[0] else None
    if crossing is not None and min(start+slope*(crossing-origin))<=0:
        crossing=None
    return dict(protocol=LOCK,fit_hash=OLD,ome_hash=track.digest(OME),embryo='201123_e4',burst=BURST,
                inputs=early,clock_min=clock,params=[scale,pump,soft],width_um=width,distance_um=distance,
                nominal_conductance_pL_min_per_pressure_unit=g,forecast_minutes=mins.tolist(),hydraulic=fits,
                linear=dict(readings=np.maximum(0,start+(mins-origin)[:,None]*slope).tolist(),cross_min=crossing))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=('freeze','score'))
    parser.add_argument('raw',type=Path)
    args=parser.parse_args()
    assert track.digest(HERE/'protocol.md')==LOCK
    assert track.digest(HERE/'sensitivity_note.md')=='4ed93c2200e608f2da835dc13cdb8b0df1833a8afe7d54c24efb110e33ca1d84'
    lock=HERE/'forecast.json'
    receipt=HERE/'forecast.sha256'
    if args.stage=='freeze':
        early=trace(frame(i,args.raw) for i in (1,7))
        primary=forecast(early)
        assert early[0]['groups']['tissue']['1.8']['volumes'][0]>early[0]['groups']['tissue']['1.8']['volumes'][1]
        primary['sensitivity_note_sha256']=track.digest(HERE/'sensitivity_note.md')
        primary['sensitivity_forecasts']={}
        for k in ('1.5','2.1'):
            if all(None not in r['groups']['tissue'][k]['volumes'] for r in early):
                f=forecast(early,k)
                primary['sensitivity_forecasts'][k]={name:f[name] for name in ('hydraulic','linear','width_um','distance_um')}
        write_new(lock,primary)
        stamp=track.digest(lock)+'\n'
        if receipt.exists():
            assert receipt.read_text()==stamp
        else:
            with receipt.open('x') as f: f.write(stamp)
        return
    assert receipt.read_text().strip()==track.digest(lock)
    pred=json.loads(lock.read_text())
    measured=trace(frame(i,args.raw) for i in (1,7,*ENDPOINTS))
    assert measured[:2]==pred['inputs']
    scores={}
    for mode in METHODS:
        for k in ('1.5','1.8','2.1'):
            obs=np.array([r['groups'][mode][k]['volumes'] for r in measured[2:]],dtype=float)
            good=np.all(np.isfinite(obs),axis=1)
            score=dict(paired_minutes=np.asarray(pred['forecast_minutes'])[good].tolist())
            for name,values in [('hydraulic',pred['hydraulic']['Radau']['readings']),('linear',pred['linear']['readings'])]:
                if good.any():
                    err=np.abs(np.asarray(values)[good]-obs[good])
                    score[name]=dict(mae_pL=float(err.mean()),mae_by_pocket_pL=err.mean(axis=0).tolist())
            score['all_observed_ranks']=[('B' if b>a else 'A' if a>b else 'tie') if np.isfinite(a+b) else None
                                        for a,b in obs]
            by_threshold=pred if k=='1.8' else pred['sensitivity_forecasts'].get(k)
            if by_threshold is not None and good.any():
                score['matched_threshold_mae_pL']={name:float(np.abs(np.array(val)[good]-obs[good]).mean())
                    for name,val in (('hydraulic',by_threshold['hydraulic']['Radau']['readings']),
                                     ('linear',by_threshold['linear']['readings']))}
            sequence=[r['groups'][mode][k]['volumes'] for r in measured]
            clocks=[(r['index']-1)/6 for r in measured]
            assert all(c1<c2 for c1,c2 in zip(clocks,clocks[1:]))
            rank=[None if None in pair else np.sign(pair[0]-pair[1]) for pair in sequence]
            confirmed=next((j for j in range(1,len(rank)-1) if rank[j-1]==1 and rank[j]==rank[j+1]==-1),None)
            score['sustained_crossover_interval_min']=None if confirmed is None else clocks[confirmed-1:confirmed+1]
            score['last_paired_min']=max((t for t,v in zip(clocks,rank) if v is not None),default=None)
            score['final_unconfirmed_reversal']=bool(rank[-2]==1 and rank[-1]==-1)
            scores.setdefault(mode,{})[k]=score
    write_new(HERE/'scores.json',dict(forecast_sha256=track.digest(lock),observations=measured,scores=scores))
    print(json.dumps(scores['tissue'],indent=1))
if __name__=='__main__':
    main()
