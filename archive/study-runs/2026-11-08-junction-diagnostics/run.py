"""Read-only analysis of pinned source fields; new diagnostic outputs on data4."""
import argparse,json,hashlib,sys,time,traceback
from datetime import datetime,timezone
from pathlib import Path
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];sys.path.insert(0,str(REPO))
import numpy as np
from scipy.special import expit
from embryo import junction_diagnostics as diag
from embryo import moving_junction as junction
SOURCE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-junction-20261108')
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-diagnostics-20261108')


def now():return datetime.now(timezone.utc).isoformat()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def write(p,data):
    p=Path(p);tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');tmp.replace(p)
def verify(pins):
    for p,h in pins.items():
        if sha(p)!=h:raise ValueError('Pinned input changed: '+str(p))


def source_pins(source):
    p=read(source/'protocol.json');verify(p['pins']);pins=p['pins'].copy()
    if read(source/'status.json')['state']!='complete':raise ValueError('Complete source study required')
    if not read(source/'review.json')['numerical_passed']:raise ValueError('Numerically accepted source required')
    for name in ['protocol.json','status.json','review.json']:pins[str(source/name)]=sha(source/name)
    for job in p['jobs']:
        folder=source/'cases'/job['key'];r=read(folder/'result.json')
        if not r['complete'] or r['job']!=job:raise ValueError('Incomplete source path')
        for name,digest in r['artifacts'].items():
            if sha(folder/name)!=digest:raise ValueError('Source artifact changed')
            pins[str(folder/name)]=digest
        pins[str(folder/'result.json')]=sha(folder/'result.json')
    return pins


def analyze(source):
    protocol=read(source/'protocol.json');s=junction.tensions();energy=[];tangents=[];removal=[]
    for job in protocol['jobs']:
        folder=source/'cases'/job['key'];history=read(folder/'history.json')
        _,_,initial_center=junction.initialize(job['dx'],seed=job['seed'])
        with np.load(folder/'fields.npz',allow_pickle=False) as fields:
            for k in [20,22,24]:
                u=fields[f'p{k:04d}'];center=np.array(history[k]['center']);expected=np.array(history[k]['expected_angles'])
                fits=diag.tangent_readout(u,job['dx'],center)
                for band in fits:
                    if band['resolved']:
                        band['sharp_angle_error']=float(np.max(abs(np.array(band['angles'])-expected)))
                        directions=np.array([x['direction'] for x in band['fits']]);band['normalized_force_residual']=float(np.linalg.norm(np.array([1.,1.3,1.6])@directions)/3.9)
                tangents.append(dict(job=job,time=k*.25,original_center=center.tolist(),original_radial=history[k]['rings'],sharp_angles=expected.tolist(),bands=fits))
                if job['seed']==0:
                    for label,origin in [('current_junction',center),('original_seed_location',initial_center)]:
                        q=diag.gaussian(job['dx'],origin)
                        energy.append(dict(job=job,time=k*.25,profile=label,probe_center=origin.tolist(),**diag.energy_response(u,q,s,job['dx'])))
            if job['seed']>0:removal.append(dict(job=job,time=6.,**diag.removal_energy(fields['p0024'],s,job['dx'])))
    planar=[]
    for dx in [.02,.01]:
        x=(np.arange(round(1/dx))+.5)*dx-.5;u=np.zeros((4,len(x)));u[0]=expit(x/.03);u[2]=1-u[0];q=np.exp(-x*x/(2*.09**2));q[[0,-1]]=0
        planar.append(dict(dx=dx,**diag.energy_response(u,q,s,dx)))
    assert [len(energy),len(tangents),len(removal),len(planar)]==[24,24,4,2]
    bands=[]
    for index in range(3):
        selected=[r['bands'][index] for r in tangents];good=[r for r in selected if r['resolved']]
        bands.append(dict(band=selected[0]['band'],total=len(selected),resolved=len(good),angle_error_min=min(x['sharp_angle_error'] for x in good) if good else None,angle_error_max=max(x['sharp_angle_error'] for x in good) if good else None,
            center_offset_min=min(x['center_offset'] for x in good) if good else None,center_offset_max=max(x['center_offset'] for x in good) if good else None))
    summary=dict(energy_probes=len(energy),verified_derivatives=sum(r['derivative_verified'] for r in energy),energy_lowering_probes=sum(r['resolved_energy_lowering'] for r in energy),
        slope_min=min(r['directional_derivative'] for r in energy),slope_max=max(r['directional_derivative'] for r in energy),positive_predicted_rate_integrals=sum(r['predicted_scaled_rate_integral']>0 for r in energy),
        removal_energy_min=min(r['energy_change'] for r in removal),removal_energy_max=max(r['energy_change'] for r in removal),tangent_bands=bands)
    return dict(complete=True,source_root=str(source),energy=energy,tangents=tangents,removal=removal,planar_controls=planar,summary=summary,
        prior_physical_failure_preserved=True,developmental_integration_allowed=False,new_developmental_histories=0)


def run(root,source):
    pins=source_pins(source)
    for p in [Path(__file__).resolve(),REPO/'embryo/junction_diagnostics.py',REPO/'tests/test_junction_diagnostics.py',REPO/'docs/junction_diagnostics.md']:
        pins[str(p)]=sha(p)
    root.mkdir(parents=True,exist_ok=False);write(root/'protocol.json',dict(created_utc=now(),source=str(source),pins=pins,indices=[20,22,24],amplitudes=[1e-6,1e-5,1e-4,1e-3],new_developmental_histories=0))
    write(root/'status.json',dict(state='running',updated_utc=now()));start=time.monotonic()
    try:
        report=analyze(source);verify(pins);write(root/'report.json',report)
        write(root/'artifacts.json',{'report.json':sha(root/'report.json'),'protocol.json':sha(root/'protocol.json')})
        write(root/'status.json',dict(state='complete',seconds=time.monotonic()-start,summary=report['summary'],updated_utc=now()))
        print(json.dumps(read(root/'status.json'),indent=2))
    except Exception:
        write(root/'failure.json',dict(traceback=traceback.format_exc(),updated_utc=now()));write(root/'status.json',dict(state='failed',updated_utc=now()));raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--source',type=Path,default=SOURCE);a=parser.parse_args();run(a.root,a.source)
