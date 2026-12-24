"""Mix a single zygote cue on a reflecting material interval, then replay development."""
import argparse
import fcntl
from pathlib import Path
import time
import traceback

import numpy as np
from scipy.fft import dct

from embryo.regulation import RegulatoryNetwork
from embryo.reporting import write_json
from . import entry_cue_part_b as B
from . import entry_cue_origin as origin
from .entry_cue_native_check import epoch
from .entry_cue_zygote_projection import inherited_fraction
from .zygote_cue_mixing_fields import OUTPUT, POSITIONS


RATES = (0., .25, 1., 2., 4., 6., 8., 10., 12., np.inf)
AMPLITUDES = (.05, .5)
PROTOCOL = B.REPO/'docs/zygote_cue_mixing_protocol.md'


def rate_name(rate):
    return 'complete' if np.isinf(rate) else f'm{rate:g}'


def material_profile(mass, integrated):
    """Edges in occupied-mass coordinates and the piecewise constant slice means."""
    if np.any(mass<0) or mass.sum()<=0 or not np.isfinite(mass).all():
        raise ValueError('Invalid slice mass')
    keep = mass>0
    edges = np.r_[0., np.cumsum(mass[keep])]
    return edges/edges[-1], integrated[keep]/mass[keep]


def cos_integrals(profile, modes):
    edges, values = profile
    k = np.pi*np.arange(1,modes+1)[:,None]
    return (np.diff(np.sin(k*edges),axis=1)/k) @ values


def uniform_bin_means(profile, bins):
    edges, values = profile
    primitive = np.r_[0.,np.cumsum(values*np.diff(edges))]
    return bins*np.diff(np.interp(np.linspace(0,1,bins+1),edges,primitive))


def mixed_projections(initial, excess, daughter0, daughter1, birth_time):
    """Return excess inherited by daughter 0 per unit initial N and unit patch amplitude."""
    cue = material_profile(initial,excess)
    owner = material_profile(daughter0+daughter1,daughter0)
    if abs(excess.sum())>1e-12*initial.sum() or birth_time<=0.:
        raise ValueError('Invalid initial cue balance or birth time')
    # The mode of wave number zero vanishes for the mass-balanced cue.
    overlap = 2*cos_integrals(cue,64)*cos_integrals(owner,64)
    modes = np.arange(1,65)
    bins = 2048
    # Independent no-flux, cell-centered finite-volume heat equation.
    fv_overlap = (dct(uniform_bin_means(cue,bins),norm='ortho') *
                  dct(uniform_bin_means(owner,bins),norm='ortho'))/bins
    fv_eigenvalues = (2*bins*np.sin(np.pi*np.arange(bins)/(2*bins)))**2
    unmixed = inherited_fraction(initial,excess,daughter0,daughter1)
    if abs(unmixed.sum())>1e-12:
        raise ValueError('Unmixed transfer leaks N')
    out = {}
    for rate in RATES:
        if rate==0 or np.isinf(rate):
            value = float(unmixed[0]) if rate==0 else 0.
            out[rate] = (value,0.,0.)
            continue
        dt_diffusion = rate*np.log(2)*birth_time/(3*np.pi**2)
        terms = overlap*np.exp(-dt_diffusion*(np.pi*modes)**2)
        full = terms.sum()
        fv = fv_overlap[1:] @ np.exp(-dt_diffusion*fv_eigenvalues[1:])
        out[rate] = (full,abs(full-terms[:32].sum()),abs(full-fv))
    return out


def make_forecast(folder):
    previous = B.read(origin.OUTPUT/folder.name/'projection.json')
    arms = {'zero':dict(delta=0.,dose=0.)}
    errors = dict(no_mixing=0.,modes=0.,finite_volume=0.)
    with np.load(folder/'slices.npz') as data:
        birth_time=float(data['time'])
        initial_n=float(data['initial_N'])
        daughter_mean=float(data['daughter_mean_N'])
        for position in POSITIONS:
            projection=mixed_projections(data['initial'],data[position],data['daughter0'],data['daughter1'],birth_time)
            for amplitude in AMPLITUDES:
                scale=initial_n*amplitude/daughter_mean
                old=previous['arms'][f'{position}_{amplitude}']['signed_dose']
                errors['no_mixing']=max(errors['no_mixing'],abs(scale*projection[0][0]-old))
                for rate,(share,mode_error,fv_error) in projection.items():
                    dose=scale*share
                    key=f'{rate_name(rate)}_{position}_{amplitude}'
                    arms[key]=dict(delta=dose*daughter_mean,dose=dose)
                    errors['modes']=max(errors['modes'],scale*mode_error)
                    errors['finite_volume']=max(errors['finite_volume'],scale*fv_error)
    if errors['no_mixing']>1e-8 or errors['modes']>1e-8 or errors['finite_volume']>1e-6:
        raise ValueError(f'Spatial projection precision failed: {errors}')
    predictions={}
    for rate in RATES:
        for amplitude in AMPLITUDES:
            pair=[arms[f'{rate_name(rate)}_pole_{side}_{amplitude}']['dose'] for side in ('plus','minus')]
            effective=min(abs(x) for x in pair) if pair[0]*pair[1]<0 else 0.
            predictions[f'{rate_name(rate)}_{amplitude}']={
                anchor: True if effective>=threshold else None
                for anchor,threshold in zip(B.ANCHORS,(.00216,.0001))}
    return dict(birth=birth_time,arms=arms,projection_errors=errors,predictions=predictions)


def anchor_scores(values, addresses, names, mapping, model, forecast, anchor):
    order=np.argsort(addresses)
    if [addresses[i] for i in order]!=[format(i,'05b') for i in range(32)]:
        raise ValueError('Expected 32 homologous descendants')
    values=values[:,:,order]
    labels=model.classify(values.reshape(len(values),-1), B.A.PRIMARY)
    indices=dict(zip(names,mapping.tolist()))
    by_arm={key:labels[i] for key,i in indices.items()}
    lineage_sign=np.repeat([1,-1],16)
    rows={}
    for amplitude in AMPLITUDES:
        rows[str(amplitude)]={}
        for rate in RATES:
            name=rate_name(rate)
            def pair(position):
                return [f'{name}_{position}_{side}_{amplitude}' for side in ('plus','minus')]
            p,m=pair('pole')
            dose=forecast['arms'][p]['dose']
            direct=int((by_arm[p]*by_arm[m]==-1).sum())
            follows=(direct==32 and dose*forecast['arms'][m]['dose']<0 and
                     np.array_equal(by_arm[p],lineage_sign*np.sign(dose)))
            pred=forecast['predictions'][f'{name}_{amplitude}'][anchor]
            rows[str(amplitude)][name]=dict(direct=direct,full_directional=follows,
                dose_plus=dose,dose_minus=forecast['arms'][m]['dose'],
                retained=dose/forecast['arms'][f'm0_pole_plus_{amplitude}']['dose'],
                polar_changed_from_zero=[int((by_arm[key]!=by_arm['zero']).sum()) for key in (p,m)],
                plane_changed_from_zero=[int((by_arm[key]!=by_arm['zero']).sum()) for key in pair('plane')],
                prediction=pred,prediction_met=(direct==32 and follows) if pred else None)
    return dict(addresses=sorted(addresses),arm_index=indices,labels=labels.tolist(),
                concentrations=values.tolist(),rows=rows)


def replay(case, forecast, reg, partial=False):
    src=B.OUT/case
    first,lookup,events=origin.source_case(src)
    chem=reg['chemistry']
    params=np.array([chem[k] for k in ('eta','theta','alpha','K','tau_g','tau_f','length_squared')])
    model=RegulatoryNetwork(np.eye(32), **{k:chem[k] for k in B.CHEM_KEYS})
    names=list(forecast['arms'])
    deltas,mapping=np.unique([forecast['arms'][k]['delta'] for k in names],return_inverse=True)
    y=np.repeat(np.array(first['paths']['2']['amounts'])[0,:,:,None],len(deltas),axis=2)
    q,u=np.array(first['q']),np.array(first['u'])
    out={}
    keys=('native_times','native_v','native_g','native_ids') if partial else ('times','volumes','graphs','ids')
    with np.load(src/('latest.npz' if partial else 'native-geometry.npz')) as data:
        for depth,i in enumerate(origin.GENERATIONS):
            times,volumes,ids=[data[f'{k}_{i}'] for k in (keys[0],keys[1],keys[3])]
            addresses=[lookup[cell] for cell in ids]
            def score(anchor,v):
                scale=B.A.R.REF.scales(v,params[0]).reshape(3,-1,1)
                return anchor_scores((y/scale).transpose(2,0,1),addresses,names,mapping,model,forecast,anchor)
            if depth==5:
                if times[0]!=B.read(src/'last_cleavage.json')['time']:
                    raise ValueError('Last-cleavage time mismatch')
                out['last_cleavage']=score('last_cleavage',volumes[0])
                if partial:
                    break
            graph=data[f'{keys[2]}_{i}']
            y,_=epoch(np.ascontiguousarray(y),times,volumes,graph,q,u,params,np.empty(0,dtype=np.int64))
            del graph
            if depth==5:
                if times[-1]!=24.:
                    raise ValueError('Incomplete endpoint')
                out['t24']=score('t24',volumes[-1])
                break
            nxt=origin.GENERATIONS[depth+1]
            next_ids=data[f'{keys[3]}_{nxt}']
            transfer=origin.wave(events[i:nxt],ids,next_ids,times[-1],True)
            y=(y.transpose(0,2,1) @ transfer.T).transpose(0,2,1).copy()
            q,u=transfer@q,transfer@u
            if depth==0:
                left,right=[[lookup[c] for c in next_ids].index(a) for a in ('0','1')]
                before=y[0].sum(axis=0)
                y[0,left]+=deltas
                y[0,right]-=deltas
                if np.min(y)<=0 or np.max(abs(y[0].sum(axis=0)-before))>1e-12*before.max():
                    raise ValueError('Cue transfer failed')
    return out


def controls(case, anchors, partial):
    prior_file=origin.OUTPUT/case/'spatial.json'
    prior=B.read(prior_file)['conditions']['spatial']['anchors'] if prior_file.exists() else None
    if not partial and prior is None:
        raise ValueError('Missing unmixed comparison')
    results={}
    for anchor,row in anchors.items():
        gpu=B.read(B.OUT/case/(anchor+'.json'))
        refs={'zero':(gpu['concentrations'][0],gpu['primary_labels'][0])}
        if prior:
            for name,val in prior[anchor]['arms'].items():
                if name!='zero':
                    refs['m0_'+name]=(val['concentrations'],val['labels'])
        err=0.
        for key,(target,labels) in refs.items():
            idx=row['arm_index'][key]
            err=max(err,float(np.max(abs(np.log(np.array(row['concentrations'][idx])/target)))))
            if row['addresses']!=gpu['addresses'] or row['labels'][idx]!=labels:
                raise ValueError(f'Lineage control failed: {case}, {anchor}, {key}')
        if err>1e-5:
            raise ValueError(f'Concentration control failed: {err}')
        results[anchor]=dict(max_log_error=err,compared=list(refs))
    return results


def run(wait):
    reg=B.read(B.REG)
    OUTPUT.mkdir(parents=True,exist_ok=True)
    with (OUTPUT/'coordinator.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        paths=(PROTOCOL,Path(__file__),Path(__file__).with_name('zygote_cue_mixing_fields.py'),B.REG)
        pins={p.name:B.sha(p) for p in paths}
        previous={}
        while True:
            overview={}
            for task in reg['tasks']:
                case=task['name'];folder=OUTPUT/case;src=B.OUT/case
                if not (folder/'slices.npz').exists():
                    overview[case]='awaiting fields'
                    continue
                forecast_file=folder/'forecast.json'
                if not forecast_file.exists():
                    write_json(forecast_file,dict(make_forecast(folder),sources=pins,
                                                  slice_sha256=B.sha(folder/'slices.npz')))
                forecast=B.read(forecast_file)
                if forecast['sources']!=pins or forecast['slice_sha256']!=B.sha(folder/'slices.npz'):
                    raise RuntimeError('Forecast provenance mismatch')
                full=(src/'result.json').exists() and (origin.OUTPUT/case/'spatial.json').exists()
                target=folder/('result.json' if full else 'cleavage.json')
                ready=full
                if not full and (src/'last_cleavage.json').exists() and (src/'latest.npz').exists():
                    with np.load(src/'latest.npz') as z:
                        ready='native_times_31' in z
                if ready and not target.exists():
                    print(case,'both anchors' if full else 'last cleavage',flush=True)
                    anchors=replay(case,forecast,reg,not full)
                    checks=controls(case,anchors,not full)
                    if full and (folder/'cleavage.json').exists():
                        saved=B.read(folder/'cleavage.json')['anchors']['last_cleavage']
                        if saved!=anchors['last_cleavage']:
                            raise RuntimeError('Checkpoint and final geometry disagree')
                    write_json(target,dict(case=case,sources=pins,anchors=anchors,controls=checks,
                                           forecast_sha256=B.sha(forecast_file)))
                if target.exists():
                    data=B.read(target)
                    if data['sources']!=pins or data['forecast_sha256']!=B.sha(forecast_file):
                        raise RuntimeError('Output provenance mismatch')
                    overview[case]={a:v['rows'] for a,v in data['anchors'].items()}
                else:
                    overview[case]='awaiting geometry'
            if overview!=previous:
                write_json(OUTPUT/'overview.json',dict(updated=B.now(),cases=overview))
                previous=overview
            if not wait or all(isinstance(v,dict) and 't24' in v for v in overview.values()):
                return
            if (B.OUT/'failure.json').exists():
                raise RuntimeError('Developmental source reports a failure')
            time.sleep(20)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wait',action='store_true')
    try:
        run(parser.parse_args().wait)
    except Exception:
        traceback.print_exc()
        raise
