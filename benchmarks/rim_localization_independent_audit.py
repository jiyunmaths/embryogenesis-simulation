"""Independent reconstruction of saved rim localization fields and effects."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from embryo.vertex_doublet import triangle_areas_gradients, signed_volume_gradient

OLD=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-cap-shape-volume-v1')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def segments(f):
    e=np.sort(np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),axis=1);u,c=np.unique(e,axis=0,return_counts=True);return u[c==1]
def distance(x,edges):
    aa=x[edges[:,0]];ab=x[edges[:,1]]-aa;den=np.sum(ab*ab,axis=1);out=[]
    for chunk in np.array_split(x,max(1,(len(x)+255)//256)):
        delta=chunk[:,None,:]-aa[None,:,:];z=np.clip(np.einsum('ijk,jk->ij',delta,ab)/den,0,1)
        out.extend(np.sqrt(np.min(np.sum((delta-z[:,:,None]*ab)**2,axis=2),axis=1)))
    return np.array(out)
def rsum(a,mask):return np.stack([np.sum(a[mask==k],axis=0) for k in range(3)])
def fields(x,cells,ii,area0):
    ikeys={tuple(sorted(map(int,t))) for t in ii};free=[np.asarray([f for f in c if tuple(sorted(map(int,f))) not in ikeys],int) for c in cells]
    patches=[];weights=np.zeros(len(x))
    for face,gamma in zip((*free,ii),(1.,1.,1.2)):
        areas,gradient=triangle_areas_gradients(x,face);patches.append(gamma*gradient);np.add.at(weights,face.ravel(),np.repeat(areas/3,3))
    patches=np.array(patches);grad=patches.sum(axis=0);volg=np.array([signed_volume_gradient(x,f)[1] for f in cells]);inv=1/weights[:,None]
    pressure=np.linalg.solve(np.einsum('kij,lij->kl',volg,volg*inv[None,:,:]),np.einsum('kij,ij->k',volg,grad*inv));pgrad=np.einsum('k,kij->ij',pressure,volg)
    velocity=-.05*(grad-pgrad)*inv;area,areag=triangle_areas_gradients(x,ii);h=areag/area0;comps=np.concatenate((patches,-pgrad[None,:,:]),axis=0);velocityparts=-.05*comps*inv[None,:,:]
    return dict(patches=patches,gradient=grad,volume_gradients=volg,pressure=pressure,projected_gradient=grad-pgrad,friction=weights,velocity=velocity,area_gradient=h,node_rate=np.einsum('ij,ij->i',h,velocity),components=np.einsum('ij,kij->ki',h,velocityparts),dissipation=np.sum(velocity**2,axis=1)*weights/.05,area=float(area.sum()))
def pair(a,b,mask):
    avg=lambda x,y:(x+y)/2
    hbar=avg(a['area_gradient'],b['area_gradient']);vbar=avg(a['velocity'],b['velocity']);dh=b['area_gradient']-a['area_gradient'];dv=b['velocity']-a['velocity']
    x=np.einsum('ij,ij->i',dh,vbar);v=np.einsum('ij,ij->i',hbar,dv);ia=1/a['friction'];ib=1/b['friction'];im=avg(ia,ib)
    dp=b['pressure']-a['pressure'];dg=b['volume_gradients']-a['volume_gradients'];pm=avg(a['pressure'],b['pressure']);gm=avg(a['volume_gradients'],b['volume_gradients']);rm=avg(a['projected_gradient'],b['projected_gradient'])
    vs=[-.05*(b['patches'][i]-a['patches'][i])*im[:,None] for i in range(3)]
    vs.extend([.05*np.einsum('k,kij->ij',dp,gm)*im[:,None],.05*np.einsum('k,kij->ij',pm,dg)*im[:,None],-.05*rm*(ib-ia)[:,None]])
    pieces=np.array([np.einsum('ij,ij->i',hbar,z) for z in vs]).T
    return dict(total=rsum(b['node_rate']-a['node_rate'],mask),area_gradient=rsum(x,mask),velocity=rsum(v,mask),velocity_components=rsum(pieces,mask))

def finite_difference(x,cells,ii,base):
    rng=np.random.default_rng(20261115);d=rng.normal(size=x.shape);d/=np.linalg.norm(d);h=1e-5
    ikeys={tuple(sorted(map(int,t))) for t in ii};free=[np.asarray([f for f in c if tuple(sorted(map(int,f))) not in ikeys],int) for c in cells]
    def value(y):
        energies=[triangle_areas_gradients(y,f)[0].sum() for f in (*free,ii)]
        return np.r_[energies[0]+energies[1]+1.2*energies[2],*[signed_volume_gradient(y,f)[0] for f in cells],energies[2]]
    measured=(value(x+h*d)-value(x-h*d))/(2*h)
    area_gradient=triangle_areas_gradients(x,ii)[1]
    gradients=np.concatenate((base['gradient'][None],base['volume_gradients'],area_gradient[None]))
    predicted=np.einsum('kij,ij->k',gradients,d)
    return float(np.max(np.abs(measured-predicted)/np.maximum(1,np.maximum(abs(measured),abs(predicted)))))

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    resultpath=a.root/'result.json';r=json.loads(resultpath.read_text());checks={'pins':all(sha(p)==h for p,h in r['pins'].items())};rows={};runs={}
    for name,entry in r['cases'].items():
        path=a.root/(name+'.npz');source=OLD/(name+'.npz')
        with np.load(path,allow_pickle=False) as z:v={k:z[k] for k in z.files}
        with np.load(source,allow_pickle=False) as z:w={k:z[k] for k in z.files}
        cells=[w['cell_faces_0'],w['cell_faces_1']];ii=w['interface_faces'];edges=segments(ii);bd=np.unique(edges);interior=np.setdiff1d(np.unique(ii),bd)
        material=np.where(distance(w['base_vertices'],edges)<=.08,0,np.where(distance(w['base_vertices'],edges)<=.16,1,2));a0=triangle_areas_gradients(w['states'][0],ii)[0].sum()
        valid=sha(path)==entry['arrays_sha'] and sha(source)==entry['input_sha'] and np.array_equal(edges,v['edges']) and np.array_equal(material,v['material_band']) and np.array_equal(w['times'],v['times'])
        rec=[];maxfield=0.;maxdistance=0.;maxinterior=0.;minboundary=np.inf
        for i,x in enumerate(w['states']):
            f=fields(x,cells,ii,a0);rec.append(f)
            for key in ('patches','gradient','volume_gradients','pressure','projected_gradient','friction','velocity','area_gradient','node_rate','components','dissipation'):
                maxfield=max(maxfield,float(np.max(np.abs(f[key]-v[key][i]))))
            d=distance(x,edges);moving=np.where(d<=.08,0,np.where(d<=.16,1,2));maxdistance=max(maxdistance,float(np.max(np.abs(d-v['moving_distance'][i]))));valid &= np.array_equal(moving,v['moving_band'][i])
            if len(interior):maxinterior=max(maxinterior,float(np.max(np.linalg.norm(f['area_gradient'][interior],axis=1))))
            minboundary=min(minboundary,float(np.max(np.linalg.norm(f['area_gradient'][bd],axis=1))))
        times=w['times'];rates=np.array([f['node_rate'].sum() for f in rec]);reg=np.array([rsum(f['node_rate'],material) for f in rec]);comp=np.array([rsum(f['components'].T,material) for f in rec]);integral=float(np.trapezoid(rates,times));ri=np.trapezoid(reg,times,axis=0);ci=np.trapezoid(comp,times,axis=0);actual=(rec[-1]['area']-a0)/a0;tol=max(1e-8,.02*max(abs(integral),abs(actual)))
        fd=finite_difference(w['states'][0],cells,ii,rec[0])
        valid &= bool(maxfield<=1e-10 and maxdistance<=1e-10 and fd<=1e-8 and (fd<=1e-8)==entry['gates']['fd'] and abs(integral-entry['integrated_area_change_fraction'])<=1e-12 and abs(actual-entry['actual_area_change_fraction'])<=1e-12 and np.allclose(ri,entry['integrated_material_rate'],rtol=1e-10,atol=1e-12) and np.allclose(ci,entry['integrated_material_components'],rtol=1e-10,atol=1e-12) and (abs(integral-actual)<=tol)==entry['gates']['integration'])
        rows[name]=dict(passed=bool(valid),frames=len(rec),max_field_abs_error=maxfield,max_distance_abs_error=maxdistance,finite_difference_error=fd,actual=actual,integral=integral,integrated_regions=ri.tolist(),integrated_components=ci.tolist(),max_interior_area_gradient_norm=maxinterior,min_over_frames_max_rim_area_gradient_norm=minboundary)
        runs[name]=(rec,material,times);print(name,'audit',valid,'frames',len(rec),flush=True)
    checks['all_12_cases_audited']=len(rows)==12 and all(v['passed'] for v in rows.values());pairs={}
    for label,entry in r['paired'].items():
        condition,n=label.split('_');a_name=f'control_{n}_dt1024';b_name=f'{condition}_{n}_dt1024';ar,mask,times=runs[a_name];br,mask2,_=runs[b_name];valid=np.array_equal(mask,mask2)
        maxpair=0.
        for time,index in (('initial',0),('final',-1)):
            q=pair(ar[index],br[index],mask)
            for key in q:maxpair=max(maxpair,float(np.max(np.abs(q[key]-entry[time][key]))))
        actual=rows[b_name]['actual']-rows[a_name]['actual'];integral=rows[b_name]['integral']-rows[a_name]['integral'];tol=max(1e-8,.02*max(abs(actual),abs(integral)))
        regs=np.array(rows[b_name]['integrated_regions'])-np.array(rows[a_name]['integrated_regions']);comps=np.array(rows[b_name]['integrated_components'])-np.array(rows[a_name]['integrated_components'])
        valid &= bool(maxpair<=1e-10 and abs(actual-entry['actual_effect'])<=1e-12 and abs(integral-entry['integrated_effect'])<=1e-12 and np.allclose(regs,entry['integrated_regions'],atol=1e-12,rtol=1e-10) and np.allclose(comps,entry['integrated_components'],atol=1e-12,rtol=1e-10) and (abs(actual-integral)<=tol)==entry['integration_gate'])
        pairs[label]=dict(passed=bool(valid),max_pair_error=maxpair,actual=actual,integral=integral,regions=regs.tolist(),components=comps.tolist())
    checks['all_9_pairs_audited']=len(pairs)==9 and all(p['passed'] for p in pairs.values())
    out=dict(producer_sha256=sha(resultpath),audit_sha256=sha(__file__),checks=checks,cases=rows,pairs=pairs)
    with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
