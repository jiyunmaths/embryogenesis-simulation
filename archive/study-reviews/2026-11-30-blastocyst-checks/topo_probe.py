import sys, numpy as np
sys.path.insert(0,'.')
from benchmarks.blastocyst_contact_topology import read_geometry
from scipy import ndimage
p='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-to-tissue-v2/zero/latest.npz'
z=np.load(p); ph=z['phi']; ca=z['phase_carry']
print('phi range',float(ph.min()),float(ph.max()),'carry range',float(ca.min()),float(ca.max()))
s=ph[0].astype(float)+ca[0]; print('cell0 phase range',s.min(),s.max())
union, owners, off, meta = read_geometry(p)
print('union max %.3f'%union.max(), 'voxels >0.5:',int((union>.5).sum()), 'raw clip(sum phi)>0.5:', int((np.clip(ph.sum(0),0,1)>.5).sum()))
for th in (.4,.5,.6):
    lab=np.where(union>th,owners,-1); faces={}
    for ax in range(3):
        a=np.moveaxis(lab,ax,0); l,r=a[:-1],a[1:]; v=(l!=r)&(l>=0)&(r>=0)
        pr=np.sort(np.stack([l[v],r[v]],1),1)
        for q,c in zip(*np.unique(pr,axis=0,return_counts=True)): faces[tuple(q)]=faces.get(tuple(q),0)+c
    cnt=np.array(list(faces.values()))
    print('th',th,'pairs with any face',len(cnt),'>=4 faces',int((cnt>=4).sum()),'median faces %.0f'%(np.median(cnt) if len(cnt) else 0))
# also what fraction of union-occupied voxels lie at an owner boundary, and union value at owner boundaries
lab=owners; occ=union
for ax in range(3):
    a=np.moveaxis(lab,ax,0); u=np.moveaxis(occ,ax,0); v=(a[:-1]!=a[1:])&(a[:-1]>=0)&(a[1:]>=0)
    print('axis',ax,'owner-boundary faces',int(v.sum()),'median union at them %.3f'%np.median(np.minimum(u[:-1],u[1:])[v]))
