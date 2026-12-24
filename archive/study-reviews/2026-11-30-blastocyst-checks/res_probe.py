import json, numpy as np
from scipy import ndimage as nd
base='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/'
for name in ['fresh-spatial-cue-inheritance-v1/h1301','zygote-to-tissue-v2/zero']:
    z=np.load(base+name+'/latest.npz'); md=json.loads(str(z['metadata'])); cf=md['config']
    ph=z['phi'].astype(float)+z['phase_carry']; occ=ph*ph*(3-2*ph); u=occ.sum(0)
    dx=2*cf['extent']/cf['grid']; mx=ph.reshape(len(ph),-1).max(1)
    print(name,'t',md['time'],'grid',cf['grid'],'extent',cf['extent'],'dx %.4f'%dx,'interface_width',cf.get('interface_width'),'-> width/dx %.2f'%(cf.get('interface_width',0)/dx))
    vol=occ.reshape(len(ph),-1).sum(1)*dx**3; r=(3*vol/4/np.pi)**(1/3)
    print('  per-cell max phase: min %.3f median %.3f max %.3f'%(mx.min(),np.median(mx),mx.max()),' equiv radius/dx median %.2f'%(np.median(r)/dx),' union max %.3f'%u.max())
    for th in (.2,.3,.4,.5):
        lab,n=nd.label(u>th); sizes=np.bincount(lab.ravel())[1:]
        print('  union>%.1f: components %d, largest share %.3f'%(th,n,sizes.max()/sizes.sum()))
