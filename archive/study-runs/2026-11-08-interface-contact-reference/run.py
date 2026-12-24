"""Bounded CPU material/contact screen. Never imports the developmental solver."""
import argparse,hashlib,json,sys,time,traceback
from datetime import datetime,timezone
from itertools import combinations
from pathlib import Path
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];sys.path.insert(0,str(REPO))
import numpy as np
from scipy.spatial.transform import Rotation
from embryo import interface_contact_reference as m
from embryo.doublet_calibration import exchange_check


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def now():return datetime.now(timezone.utc).isoformat()
def write(p,data):
    tmp=Path(str(p)+'.tmp');tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');tmp.replace(p)
def verify(pins):
    for path,digest in pins.items():
        if sha(path)!=digest:raise ValueError('Pinned source changed: '+path)


def screen(root):
    root.mkdir(parents=True,exist_ok=False);start=time.monotonic();s=m.panel_tensions();delta=.03
    files=[Path(__file__).resolve(),REPO/'embryo/interface_contact_reference.py',REPO/'embryo/doublet_calibration.py',REPO/'embryo/transport.py',REPO/'tests/test_interface_contact_reference.py',REPO/'docs/interface_contact_reference.md']
    pins={str(p):sha(p) for p in files}
    protocol=dict(created_utc=now(),source_sha256=pins,tensions=s.tolist(),delta=delta,spacings=[.01,.005],clocks=[.00005,.000025],seeds=[0.,.001],end=.2,new_developmental_histories=0,production_backend_changed=False)
    write(root/'protocol.json',protocol)
    try:
        write(root/'status.json',dict(state='running',stage='material',completed=0,total=8,updated_utc=now()))
        planar=[]
        for pair in combinations(range(4),2):
            errors=[]
            for dx in protocol['spacings']:
                u=m.planar(s,pair,dx,delta);energy,force=m.energy_force(u,s,dx,delta)
                reduced=s[np.ix_(pair,pair)];er,fr=m.energy_force(u[list(pair)],reduced,dx,delta)
                error=abs(energy/s[pair]-1);errors.append(error)
                planar.append(dict(pair=list(pair),dx=dx,energy=energy,target=float(s[pair]),relative_error=error,
                    reduction_energy_error=abs(energy-er),reduction_force_error=float(np.max(abs(force[list(pair)]-fr))),
                    passed=bool(error<=.01 and abs(energy-er)<=1e-10 and np.max(abs(force[list(pair)]-fr))<=1e-10)))
            if errors[1]>errors[0]:planar[-1]['passed']=False
        rng=np.random.default_rng(813);u=rng.uniform(.2,1,size=(4,9,11));u/=u.sum(0);v=rng.normal(size=u.shape);v-=v.mean(0)
        dx=.02;h=1e-6;e,f=m.energy_force(u,s,dx,delta)
        finite=(m.energy_force(u+h*v,s,dx,delta)[0]-m.energy_force(u-h*v,s,dx,delta)[0])/(2*h)
        analytic=float(np.sum(f*v)*dx**2);relative=abs(finite-analytic)/max(abs(finite),abs(analytic),1e-12)
        perm=[2,0,3,1];ee,ff=m.energy_force(u[perm],s[np.ix_(perm,perm)],dx,delta);velocity=m.rate(u,f)
        material=dict(additive_fit_max_residual=m.additive_fit(s)[1],gradient_relative_error=relative,
            permutation_energy_error=abs(ee-e),permutation_force_error=float(np.max(abs(ff-f[perm]))),
            phase_rate_sum_error=float(np.max(abs(velocity.sum(0)))),energy_rate=float(np.sum(f*velocity)*dx**2))
        material['passed']=bool(material['additive_fit_max_residual']>.1 and relative<=1e-6 and material['permutation_energy_error']<=1e-10 and material['permutation_force_error']<=1e-10 and material['phase_rate_sum_error']<=1e-10 and material['energy_rate']<=0 and all(x['passed'] for x in planar))
        paths=[];endpoints={}
        for dx in protocol['spacings']:
            for seed in protocol['seeds']:
                for dt in protocol['clocks']:
                    key=f'dx{dx:g}_seed{seed:g}_dt{dt:g}'
                    u=m.planar(s,(0,2),dx,delta,seed);initial_peak=float(u[[1,3]].max());t=time.monotonic()
                    final,r=m.evolve(u,s,dx,delta,dt,protocol['end']);endpoints[key]=final
                    peak=float(final[[1,3]].max());max_peak=max(r['phase_maxima'][1],r['phase_maxima'][3]);error=abs(r['final_energy']/s[0,2]-1)
                    r.update(key=key,dx=dx,dt=dt,seed=seed,initial_absent_peak=initial_peak,final_absent_peak=peak,maximum_absent_peak=max_peak,relative_planar_energy_error=error,seconds=time.monotonic()-t)
                    r['passed']=bool(r['simplex_error']<=1e-12 and r['minimum_phase']>=0 and r['max_energy_increase']<=1e-12 and r['boundary_change']==0 and (max_peak<=1e-12 if seed==0 else max_peak<=1.01*initial_peak) and (dx!=.005 or error<=.01))
                    paths.append(r);print(key,'passed',r['passed'],'seed',initial_peak,peak,flush=True)
                    write(root/'status.json',dict(state='running',stage='material',completed=len(paths),total=8,updated_utc=now()))
        paired=[]
        for a in paths:
            for b in paths:
                if a['dx']==b['dx'] and a['seed']==b['seed'] and a['dt']==2*b['dt']:
                    error=float(np.max(abs(endpoints[a['key']]-endpoints[b['key']])))
                    paired.append(dict(left=a['key'],right=b['key'],max_field_difference=error,passed=error<=1e-4))
        junctions=[]
        for tensions in [[1.,1.,1.],[1.,1.3,1.6]]:
            for initial in [[.2,-.15],[-.12,.2]]:
                r=m.sharp_junction(tensions,initial);r.update(tensions=tensions,start=initial,passed=r['force_residual']<=1e-7 and r['angle_error']<=1e-4);junctions.append(r)
        contacts=[]
        for radius in [.15,.2]:
            for vertices in [64,128]:
                for rotated in [False,True]:
                    rotation=Rotation.from_rotvec([.3,.7,.2]).as_matrix() if rotated else np.eye(3);n=rotation[:,2]
                    a=m.disk_face(radius,vertices,rotation)
                    for gapratio in [0.,.25,1.,4.]:
                        b=m.disk_face(radius,vertices,rotation,z=gapratio*.0425)
                        area=m.shared_face_area(a,b,n,-n);reference=np.pi*radius**2 if gapratio==0 else 0.
                        error=abs(area-reference)/(np.pi*radius**2);exchange=exchange_check(area,[.02,.05],.3)
                        contacts.append(dict(radius=radius,vertices=vertices,rotated=rotated,gap_over_old_epsilon=gapratio,area=area,reference_area=reference,error_over_disk_area=error,
                            exchange=exchange,passed=bool(error<=.01 and all(x['passed'] for x in exchange.values()) and (gapratio==0 or all(x['g']==0 and x['max_concentration_error']==0 for x in exchange.values())))))
        assert [len(planar),len(paths),len(paired),len(junctions),len(contacts)]==[12,8,4,4,32]
        verify(pins)
        report=dict(complete=True,material=material,planar=planar,paths=paths,paired=paired,sharp_junctions=junctions,explicit_contacts=contacts,
            diffuse_material_passed=bool(material['passed'] and all(x['passed'] for x in paths+paired)),
            sharp_junction_reference_passed=all(x['passed'] for x in junctions),explicit_contact_reference_passed=all(x['passed'] for x in contacts),
            diffuse_junction_validated=False,diffuse_to_contact_reconstruction_validated=False,developmental_integration_allowed=False,new_developmental_histories=0,seconds=time.monotonic()-start,reviewed_utc=now())
        np.savez_compressed(root/'endpoints.npz',**endpoints);write(root/'report.json',report)
        write(root/'artifacts.json',{name:sha(root/name) for name in ['protocol.json','endpoints.npz','report.json']})
        write(root/'status.json',{k:report[k] for k in ['complete','diffuse_material_passed','sharp_junction_reference_passed','explicit_contact_reference_passed','developmental_integration_allowed','seconds']}|dict(state='complete',completed=8,total=8,updated_utc=now()))
        print(json.dumps(json.loads((root/'status.json').read_text()),indent=2),flush=True)
    except Exception:
        write(root/'failure.json',dict(traceback=traceback.format_exc(),updated_utc=now()));raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,default=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/interface-contact-reference-20261108'));a=parser.parse_args();screen(a.root)
