"""Independent all-frame audit of the smooth-shell dynamic refinement screen."""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull
from embryo.vertex_doublet import triangle_areas_gradients, signed_volume_gradient


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def closed(f):
    e=np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]);_,inv,c=np.unique(np.sort(e,axis=1),axis=0,return_inverse=True,return_counts=True)
    return bool(np.all(c==2) and np.all(np.bincount(inv,weights=np.where(e[:,0]<e[:,1],1,-1))==0))


def snapshot(x,f):
    # Reference NumPy production kernels; metric/pressure, quadrupole and
    # mesh guards are independently assembled from geometric definitions.
    areas,g=triangle_areas_gradients(x,f); vol,vg=signed_volume_gradient(x,f)
    w=np.zeros(len(x));np.add.at(w,f.ravel(),np.repeat(areas/3,3))
    p=np.sum(vg*g/w[:,None])/np.sum(vg*vg/w[:,None]);velocity=-.05*(g-p*vg)/w[:,None]
    tri=x[f];edges=np.roll(tri,-1,axis=1)-tri; length2=np.sum(edges*edges,axis=2)
    quality=4*np.sqrt(3)*areas/length2.sum(axis=1)
    # Exact barycentric second moment, independent pairwise sum expression.
    q=np.zeros((3,3))
    for i in range(3):
        q+=np.einsum('f,fi,fj->ij',areas,tri[:,i],tri[:,i])/6
        for j in range(i+1,3):
            q+=(np.einsum('f,fi,fj->ij',areas,tri[:,i],tri[:,j])+np.einsum('f,fi,fj->ij',areas,tri[:,j],tri[:,i]))/12
    q=q/np.trace(q)
    hull=ConvexHull(x); hullsame=set(map(tuple,np.sort(hull.simplices,axis=1)))==set(map(tuple,np.sort(f,axis=1))) and len(hull.vertices)==len(x)
    return dict(E=float(areas.sum()),V=vol,area_min=float(areas.min()),edge_min=float(np.sqrt(length2.min())),quality=float(quality.min()),
       D=float(-np.sum(g*velocity)),vconstraint=float(abs(np.sum(vg*velocity))),eigen=np.linalg.eigvalsh(q),hull=bool(hullsame),metric_min=float(w.min()))


def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    src=json.loads((a.root/'result.json').read_text());checks={'pins_unchanged':src['pins_before']==src['pins_after'] and all(sha(p)==h for p,h in src['pins_before'].items())}; rows={};end={}
    for name,entry in src['paths'].items():
        path=a.root/(name+'.npz');
        with np.load(path,allow_pickle=False) as z: states=z['states'];faces=z['faces'];targets=z['target_volumes'];dts=z['dt']
        valid=sha(path)==entry['frames_sha256'] and len(states)==len(entry['records'])+1==len(dts)+1 and closed(faces) and np.all(np.isfinite(states));clock=Fraction(0)
        maximum_volume_error=0.;max_energy_report_error=0.;max_rate_report_error=0.;max_budget_excess=0.;minimum_quality=1.;all_hulls=True;all_oriented=True;all_nonincreasing=True; min_metric=np.inf
        prev=snapshot(states[0],faces);initial=prev;all_hulls &= prev['hull'];min_metric=min(min_metric,prev['metric_min'])
        for i,(x,dt,record) in enumerate(zip(states[1:],dts,entry['records'])):
            current=snapshot(x,faces);all_hulls &= current['hull'];min_metric=min(min_metric,current['metric_min']);clock+=Fraction.from_float(float(dt))
            old=states[i][faces];new=x[faces];o=np.cross(old[:,1]-old[:,0],old[:,2]-old[:,0]);n=np.cross(new[:,1]-new[:,0],new[:,2]-new[:,0]);all_oriented &= bool(np.all(np.einsum('ij,ij->i',o,n)>0))
            maximum_volume_error=max(maximum_volume_error,abs(current['V']/targets[0]-1));minimum_quality=min(minimum_quality,current['quality']);all_nonincreasing &= current['E']-prev['E']<=1e-11
            max_energy_report_error=max(max_energy_report_error,abs(current['E']-record['energy_after']),abs(prev['E']-record['energy_before']))
            max_rate_report_error=max(max_rate_report_error,abs(prev['D']-record['dissipation_rate']))
            delta=prev['E']-current['E'];predict=float(dt)*prev['D'];budget=.01*max(abs(delta),abs(predict))+128*np.finfo(float).eps*max(1.,abs(prev['E']))
            max_budget_excess=max(max_budget_excess,abs(delta-predict)-budget)
            valid &= bool(dt==record['accepted_dt'] and 0<dt<=1/int(name.split('_')[1]) and current['quality']>=.05 and current['area_min']>=1e-10 and current['edge_min']>=1e-8 and current['vconstraint']<=1e-10)
            prev=current
        loss=(initial['E']-prev['E'])/initial['E'];eig=prev['eigen'];end[name]=(loss,eig,initial['eigen'])
        valid &= bool(clock==Fraction(1,128) and maximum_volume_error<=1e-10 and minimum_quality>=.05 and all_hulls and all_oriented and all_nonincreasing and min_metric>0 and max_budget_excess<=1e-11 and max_energy_report_error<=1e-9 and max_rate_report_error<=1e-9 and abs(loss-entry['loss_fraction'])<=1e-12 and np.max(np.abs(eig-entry['end']['quadrupole_eigenvalues']))<=1e-12)
        rows[name]=dict(passed=bool(valid),steps=len(dts),clock=str(clock),max_volume_error=maximum_volume_error,min_quality=minimum_quality,all_hulls=bool(all_hulls),all_face_orientations_preserved=bool(all_oriented),max_energy_report_error=max_energy_report_error,max_rate_report_error=max_rate_report_error,max_budget_excess=max_budget_excess,loss=loss,eigen=eig.tolist(),initial_eigen=initial['eigen'].tolist(),eigen_change=(eig-initial['eigen']).tolist(),initial_rate=initial['D'])
        print(name,'audit',valid,'steps',len(dts),flush=True)
    def compare(a,b):
        x,y=end[a],end[b];return abs(x[0]-y[0]),float(np.max(np.abs(x[1]-y[1])))
    time={str(n):compare(f'{n}_4096',f'{n}_8192') for n in (162,642,2562)};space=[compare('162_8192','642_8192'),compare('642_8192','2562_8192')]
    checks.update(all_cases=all(v['passed'] for v in rows.values()) and len(rows)==6, temporal_energy=all(v[0]<=1e-5 for v in time.values()),temporal_quadrupole=all(v[1]<=1e-4 for v in time.values()),spatial_energy=space[1][0]<space[0][0] and space[1][0]<=1e-4,spatial_quadrupole=space[1][1]<space[0][1] and space[1][1]<=1e-3)
    evolution_changes=[]
    for left,right in [('162_8192','642_8192'),('642_8192','2562_8192')]:
        a1,b1=end[left],end[right]
        evolution_changes.append(float(np.max(np.abs((a1[1]-a1[2])-(b1[1]-b1[2])))))
    out=dict(producer_sha256=sha(a.root/'result.json'),audit_sha256=sha(__file__),checks=checks,cases=rows,time_comparisons=time,space_comparisons=space,exploratory_spatial_quadrupole_change_differences=evolution_changes)
    with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(checks),flush=True)

if __name__=='__main__':main()
