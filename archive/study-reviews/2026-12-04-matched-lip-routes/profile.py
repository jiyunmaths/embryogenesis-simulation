"""Descriptive pressure samples across each complete wet section (not used in the pass rule)."""
from make import *
from sections import integrate
def sample(mesh,field):
    x,t=load(mesh);z=x[t];p=np.load(field)['p'];vp=np.broadcast_to(p[:,None,None],(len(p),4,1))
    out=[]
    for dx in [0.000181,0.000721,0.00271,0.01091,0.02791,0.05581]:
        row={'distance_from_port_um':dx}
        for end,key in [(-1,'left'),(1,'right')]:
            q,a=integrate(z,vp,end*(1-dx));row[key+'_mean_Pa']=float(q/a)
        out.append(row)
    return out
if __name__=='__main__':
    s=Path(sys.argv[1]); d={}
    for key,w,name in [('R2',PRE,'r2'),('n10',WALL,'n10')]+[(c+'/'+n,s/c,n) for c in ['','wide','fine_join','wide2'] for n in ['r0','r1']]:
        if (w/(name+'_flow.json')).is_file():d[key]=sample(w/(name+'_mesh.npz'),w/(name+'_fields.npz'))
    write(s/'section_pressure.json',d)
