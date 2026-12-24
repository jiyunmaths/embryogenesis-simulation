"""Independent saved-frame audit of projected moving doublets.

Reconstruct geometry, midpoint map, physical metric, dense projected KKT solve,
timesteps and energy budget without importing the restricted-motion producer.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import numpy as np
from benchmarks.rim_graded_subdivision import audit, quality
from benchmarks.rim_line_friction_moving_independent_audit import area, fields
from benchmarks.rim_young_independent_audit import calc

ROOT = Path(__file__).resolve().parents[1]
BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
PRIOR = BASE/'rim-line-friction-matched-clock-v1'
AUDIT = ROOT/'archive/study-reviews/2026-11-15-rim-matched-clock/matched-clock-independent-reconciliation.json'

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def independent_map(n, cells, interface):
    edges = {}
    def split(faces):
        result = []
        for a, b, c in faces:
            mids = []
            for i, j in ((a,b),(b,c),(c,a)):
                key = tuple(sorted((int(i),int(j))))
                if key not in edges:
                    edges[key] = n + len(edges)
                mids.append(edges[key])
            ab, bc, ca = mids
            result.extend(((a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)))
        return np.asarray(result, int)
    child = [split(f) for f in cells]
    child_i = split(interface)
    P = np.zeros((n+len(edges),n))
    P[:n] = np.eye(n)
    for (i,j), k in edges.items():
        P[k,i] = P[k,j] = .5
    return P, child, child_i

def independent_volume_gradients(x, cells):
    gradients=[]
    for faces in cells:
        points=x[faces]; a,b,c=points[:,0],points[:,1],points[:,2]
        grad=np.zeros_like(x)
        for k, derivative in enumerate((np.cross(b,c),np.cross(c,a),np.cross(a,b))):
            np.add.at(grad,faces[:,k],derivative/6.)
        gradients.append(grad)
    return np.asarray(gradients)

def run(folder):
    source = folder/'result.json'
    result = json.loads(source.read_text())
    prior = json.loads((PRIOR/'result.json').read_text())
    oldaudit = json.loads(AUDIT.read_text())
    checks = {'pins': result['pins_before'] == result['pins_after'] and all(sha(p)==h for p,h in result['pins_before'].items()),
              'prior_audit': oldaudit['passed'] and oldaudit['producer_hash']==sha(PRIOR/'result.json'),
              'case_set': set(result['cases']) == {f'{s}_restricted_dt{d}' for s in ('control','shape') for d in (2048,4096)},
              'completed': bool(result['complete']) and not result['errors']}
    rows = {}
    for name, row in result['cases'].items():
        label, _, denom = name.split('_'); den = int(denom[2:])
        datafile = folder/(name+'.npz')
        with np.load(datafile, allow_pickle=False) as z:
            saved = {k:z[k] for k in z.files}
        with np.load(PRIOR/f'{label}_n16_dt{den}.npz', allow_pickle=False) as z:
            coarse = {k:z[k] for k in z.files}
        nested_dir = BASE/('rim-line-friction-nested-clock-v1' if den==2048 else 'rim-line-friction-nested-finer-time-v1')
        with np.load(nested_dir/f'{label}_nested_dt{den}.npz', allow_pickle=False) as z:
            nested = {k:z[k] for k in z.files}
        q0=coarse['states'][0]; P, fc, fi=independent_map(len(q0), [coarse['cell_faces_0'],coarse['cell_faces_1']],coarse['interface_faces'])
        states=saved['states']; cells=[saved['cell_faces_0'],saved['cell_faces_1']]; ii=saved['interface_faces']; target=saved['target_volumes']
        start_ok=(np.array_equal(P,saved['prolongation']) and all(np.array_equal(a,b) for a,b in zip(fc,cells)) and np.array_equal(fi,ii) and
                  np.array_equal(P@q0,states[0]) and np.array_equal(states[0],nested['states'][0]) and
                  np.array_equal(target,nested['target_volumes']) and np.array_equal(ii,nested['interface_faces']) and
                  all(np.array_equal(a,nested[k]) for a,k in zip(cells,('cell_faces_0','cell_faces_1'))))
        maxima=dict(field=0.,subspace=0.,kkt=0.,tangency=0.,energy_identity=0.,volume=0.,budget_excess=0.,record_energy=0.,record_rate=0.,step_retraction=0.,retraction_norm=0.,metric_symmetry=0.)
        minimum_quality=1.; minimum_interface=1.; minimum_eigenvalue=float('inf'); geoms=[]; rates=[]
        valid=bool(start_ok and sha(datafile)==row['states_sha'] and len(states)==len(row['records'])+1)
        for i,x in enumerate(states):
            geom=calc(x,cells,ii,1.2,.05); f=fields(x,cells,ii,geom['gradient'],.2)
            m=f['metric_weights']; g=geom['gradient']; vg=independent_volume_gradients(x,cells); B=P.T@(m[:,None]*P)
            gq=P.T@g; C=np.array([P.T@u for u in vg]); bg=np.linalg.solve(B,gq); bc=np.array([np.linalg.solve(B,c) for c in C])
            gram=np.einsum('kij,lij->kl',C,bc); pressure=np.linalg.solve(gram,np.einsum('kij,ij->k',C,bg))
            resid=gq-np.einsum('k,kij->ij',pressure,C); qv=-.05*np.linalg.solve(B,resid); v=P@qv
            diss=float(np.sum(m[:,None]*v*v)/.05); E=geom['energy']; vol=geom['volumes']
            expected={'q':x[:len(q0)],'gradient':g,'volume_gradients':vg,'velocity':v,'area_weights':f['area_weights'],
              'line_weights':f['line_weights'],'metric_weights':m,'multipliers':pressure,'nodal_dissipation':m*np.sum(v*v,axis=1)/.05,
              'restricted_force':-resid,'coarse_metric':B,'energy':E,'volumes':vol}
            for key,val in expected.items(): maxima['field']=max(maxima['field'],float(np.max(abs(saved[key][i]-val))))
            maxima['subspace']=max(maxima['subspace'],float(np.max(abs(P@x[:len(q0)]-x))))
            maxima['kkt']=max(maxima['kkt'],float(np.max(abs(resid+B@qv/.05))/max(1.,np.max(abs(gq)))))
            maxima['tangency']=max(maxima['tangency'],float(np.max(abs(np.einsum('kij,ij->k',vg,v)))/max(1.,np.linalg.norm(vg)*np.linalg.norm(v))))
            maxima['energy_identity']=max(maxima['energy_identity'],float(abs(np.sum(g*v)+diss)/max(1.,abs(diss))))
            maxima['volume']=max(maxima['volume'],float(np.max(abs(vol-target)/target)))
            minimum_eigenvalue=min(minimum_eigenvalue,float(np.linalg.eigvalsh(B).min()))
            maxima['metric_symmetry']=max(maxima['metric_symmetry'],float(np.max(abs(B-B.T))))
            minimum_quality=min(minimum_quality,*(float(np.min(quality(x,face))) for face in cells))
            minimum_interface=min(minimum_interface,float(np.min(quality(x,ii))))
            valid &= bool(geom['closed'] and audit(x,cells,ii)['passed'])
            geoms.append(geom); rates.append(diss)
            if i:
                rec=row['records'][i-1]; dt=rec['accepted_dt']; prev=geoms[-2]; loss=prev['energy']-E; pred=dt*rates[-2]
                tol=.01*max(abs(loss),abs(pred))+128*np.finfo(float).eps*max(1.,abs(prev['energy']))
                maxima['budget_excess']=max(maxima['budget_excess'],abs(loss-pred)-tol)
                maxima['record_energy']=max(maxima['record_energy'],abs(prev['energy']-rec['energy_before']),abs(E-rec['energy_after']))
                maxima['record_rate']=max(maxima['record_rate'],abs(rates[-2]-rec['dissipation_rate']))
                displacement=x-(states[i-1]+dt*saved['velocity'][i-1]); maxima['step_retraction']=max(maxima['step_retraction'],float(np.max(abs(displacement-P@displacement[:len(q0)]))))
                maxima['retraction_norm']=max(maxima['retraction_norm'],abs(float(np.linalg.norm(displacement))-rec['volume_correction_norm']))
                clock=Fraction(int(saved['clock_numerators'][i]),int(saved['clock_denominators'][i]))
                valid &= bool(dt==1/den and clock==Fraction(i,den) and Fraction.from_float(float(saved['times'][i]))==clock and E-prev['energy']<=1e-11)
        e0=geoms[0]['energy']; energy_loss=(e0-geoms[-1]['energy'])/e0; a0=area(states[0],ii); area_change=(area(states[-1],ii)-a0)/a0
        journal=json.loads((folder/(name+'.journal.json')).read_text())
        attempts=row['attempts']
        attempts_ok = len(attempts)==len(states)-1 and all(a['accepted'] and a['physical_step_accepted'] and a['energy_accounting_checked'] and a['dt']==1/den and a['original_requested_dt']==1/den and a['budget_halvings']==0 for a in attempts)
        valid &= bool(attempts_ok and len(states)-1==den//128 and row['clock']=='1/128' and not row['issue'] and all(row['gates'].values()) and
          journal['metadata']['pins']==result['pins_before'] and sha(folder/journal['checkpoint']['file'])==journal['checkpoint']['sha256'] and journal['status']=='completed' and
          maxima['field']<=1e-9 and maxima['subspace']<=1e-13 and maxima['step_retraction']<=1e-13 and maxima['kkt']<=1e-10 and
          maxima['tangency']<=1e-10 and maxima['energy_identity']<=1e-10 and maxima['volume']<=1e-10 and maxima['budget_excess']<=1e-11 and
          maxima['record_energy']<=1e-9 and maxima['record_rate']<=1e-9 and maxima['retraction_norm']<=1e-9 and maxima['metric_symmetry']<=1e-12 and minimum_quality>=.15 and minimum_interface>=.5 and minimum_eigenvalue>0 and
          abs(energy_loss-row['energy_loss_fraction'])<=1e-12 and abs(area_change-row['area_change_fraction'])<=1e-12)
        rows[name]=dict(passed=bool(valid),steps=len(states)-1,matched_start=bool(start_ok),attempts_ok=bool(attempts_ok),maxima=maxima,min_quality=minimum_quality,
                        min_interface_quality=minimum_interface,min_metric_eigenvalue=minimum_eigenvalue,area_change=area_change,energy_loss=energy_loss,input_sha=sha(datafile))
        print(name, 'verified', valid, 'steps',len(states)-1,flush=True)
    checks['all_frames'] = len(rows)==4 and all(v['passed'] for v in rows.values())
    effects={str(d):rows[f'shape_restricted_dt{d}']['area_change']-rows[f'control_restricted_dt{d}']['area_change'] for d in (2048,4096)} if len(rows)==4 else {}
    comparison={}
    if effects:
        a,b=effects['2048'],effects['4096']; time=abs(a)>1e-6 and abs(b)>1e-6 and a*b>0 and abs(a-b)<=.5*min(abs(a),abs(b))
        branches={s:dict(area=abs(rows[f'{s}_restricted_dt2048']['area_change']-rows[f'{s}_restricted_dt4096']['area_change']),energy=abs(rows[f'{s}_restricted_dt2048']['energy_loss']-rows[f'{s}_restricted_dt4096']['energy_loss'])) for s in ('control','shape')}
        time &= all(v['area']<=1e-5 and v['energy']<=1e-6 for v in branches.values())
        parts={}
        for d in (2048,4096):
            coarse=prior['comparison']['effects']['n16'][str(d)]; full=prior['comparison']['effects']['nested'][str(d)]; total=full-coarse
            p=[effects[str(d)]-coarse,full-effects[str(d)]]; cls=[('above' if abs(v)>=.25*abs(total) else 'below') if abs(total)>1e-6 else 'unresolved' for v in p]
            parts[str(d)]=dict(total=total,parts=p,classifications=cls)
        A,B=parts['2048'],parts['4096']; threshold=.25*min(abs(A['total']),abs(B['total']))
        stable=[A['classifications'][i]==B['classifications'][i] and A['classifications'][i]!='unresolved' and (A['classifications'][i]!='above' or A['parts'][i]*B['parts'][i]>0) and abs(A['parts'][i]-B['parts'][i])<=threshold for i in (0,1)]
        comparison=dict(effects=effects,time_passed=bool(time),branches=branches,decomposition=parts,component_stable=stable,
                        qualified=bool(time and min(abs(A['total']),abs(B['total']))>1e-6 and all(stable)))
        saved_cmp=result.get('comparison',{}); same=bool(saved_cmp) and saved_cmp['qualified']==comparison['qualified'] and saved_cmp['time_passed']==comparison['time_passed'] and saved_cmp['component_stable']==stable
        for d in (2048,4096):
            sd=str(d); same &= abs(saved_cmp['effects'][sd]-effects[sd])<=1e-12 and saved_cmp['decomposition'][sd]['classifications']==parts[sd]['classifications'] and max(abs(x-y) for x,y in zip(saved_cmp['decomposition'][sd]['parts'],parts[sd]['parts']))<=1e-12
        checks['comparison_reproduced']=bool(same)
    else: checks['comparison_reproduced']=False
    return dict(passed=all(checks.values()),checks=checks,cases=rows,comparison=comparison,producer_sha256=sha(source),audit_sha256=sha(__file__))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    report=run(a.root)
    with a.output.open('x') as f: json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':report['passed'],'checks':report['checks'],'comparison':report['comparison']},indent=2),flush=True)
