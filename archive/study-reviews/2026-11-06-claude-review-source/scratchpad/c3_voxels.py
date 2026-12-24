# Which voxels matter, measured from saved fields. Costs follow cells x voxels.
import numpy as np
S='/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies'
dx=2*2.24/120;print('dx',dx,'eps/dx',.085/dx)
paths={'32 cells':S+'/fresh-regulatory-h1203/material/h1203_material_fine/final.npz','64 cells':S+'/whole-generation-feedback-h1203-optimized-resume/division/h1203_division_fine/final.npz'}
for name,p in paths.items():
    with np.load(p,allow_pickle=False) as z:phi=z['phi']
    N=phi.shape[0];M=120**3;V=(phi.astype(np.float64)**2*(3-2*phi.astype(np.float64))).reshape(N,-1).sum(1)*dx**3
    print('\n',name,'cells',N,'V mean %.5f (expected total ~2.145 -> %.5f)'%(V.mean(),2.145/N),'peak phi med %.3f'%np.median(phi.reshape(N,-1).max(1)))
    D=2*(3*V.mean()/(4*np.pi))**(1/3);print('  equivalent diameter %.3f = %.1f voxels; eps/R %.3f'%(D,D/dx,.085/(D/2)))
    for th in (1e-4,1e-3,1e-2):
        act=(phi>th).reshape(N,-1).sum(1);occ=(phi>th).any(0)
        idx=np.argwhere(occ);lo,hi=idx.min(0),idx.max(0)+1;bb=np.prod(hi-lo)
        boxes=[]
        for i in range(N):
            ii=np.argwhere(phi[i]>th);boxes.append(np.prod(ii.max(0)+1-ii.min(0)))
        boxes=np.array(boxes)
        print(f'  phi>{th:g}: active voxels per cell {act.mean():.0f} ({act.mean()/M:.2%}); tissue bbox {tuple(hi-lo)} = {bb/M:.1%} of grid; per-cell boxes mean {boxes.mean():.0f} ({boxes.mean()/M:.2%}) -> speedup bound tissue crop {M/bb:.1f}x, per-cell box {M/boxes.mean():.1f}x')
    del phi
print('\nExplicit stability for interface diffusion: dt_max ~ dx^2/(6 gamma eps^2):',dx**2/(6*1.25*.085**2),' used dt 0.000234375 ->',dx**2/(6*1.25*.085**2)/.000234375,'x below')
print('Steps to t=24: fine',24/.000234375,'refined',24/.0001171875)
