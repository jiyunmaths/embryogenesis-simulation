"""Independent scoring from saved trajectories. No invocation of a live experiment."""
from shared import *
from sections import snapshot
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
EVENTS=['completed','exterior crossing','chamber exhausted','lost wet mesh/path','solver failure']
def jget(p):return json.loads(p.read_text())
def ensure(S):
    for p in S.glob('*receipt.json'):
        for k,v in jget(p)['files'].items(): assert digest(Path(k))==v,k

def flow(S):
    data=jget(S/'stokes.json');cases={};cv={};rc={};checks={}
    exact=np.pi*.85**3*.22**3/(4*.02*2*(.85**2+.22**2))
    duct={i:abs(data['duct_'+str(i)]['static']['flow'][0]/exact-1) for i in (6,10,14)}
    checks['duct']=duct[14]<=.04
    for key,tt in [('opening',2),('loaded',7),('release',7.05)]:
        h,r,dh,dr=get(S,tt);fine=data[f'{key}_14'];middle=data[f'{key}_10']
        for name,move,head in [('static',0,1),('moving',1,0),('combined',1,1)]:
            if move and key=='loaded':continue
            u=fine[name];v=middle[name];q=np.array(u['flow']);big=max(abs(q[[0,2]]).max(),1e-9)
            pred=snapshot(h,r,dh*move,dr*move,head)
            cv[key+'_'+name]=dict(q=float(np.max(abs(q-v['flow']))/big),
                                 p=abs(u['mean_p']-v['mean_p'])/max(1.,abs(u['mean_p'])))
            # compare both ports and mean pressure, with the stated near-zero flow/pressure normalization.
            err=dict(q=float(np.max(abs(q[[0,2]]-pred['flow'][[0,2]]))/big),p=abs(u['mean_p']-pred['mean_p'])/max(1.,abs(u['mean_p'])))
            if move:
                vv=data[key+'_clock'][name]
                rc[key+'_'+name]=dict(q=np.max(abs(q-vv['flow']))/big,p=abs(u['mean_p']-vv['mean_p'])/max(1.,abs(u['mean_p'])))
            cases[key+'_'+name]=dict(stokes=u,axial={k:v for k,v in pred.items() if k!='p'},axial_errors=err)
            checks[key+'_'+name+'_continuity']=abs(u['balance'])<=.01*big
            assert u['power_in']>=-1e-8
        checks[key+'_equal']=np.max(abs(np.array(fine['equal']['flow'])))<1e-9 and abs(fine['equal']['mean_p']-1)<1e-9
    checks['spatial']=max(max(x.values()) for x in cv.values())<=.05
    checks['clock']=max(max(x.values()) for x in rc.values())<=.05
    u=cases['opening_moving']['stokes'];v=cases['release_moving']['stokes']
    checks['opposing_source_signs']=u['flow'][0]>0>u['flow'][2] and v['flow'][0]<0<v['flow'][2] and u['mean_p']<0<v['mean_p']
    return dict(checks=checks,qualified=all(checks.values()),duct_relative_error=duct,reference_mesh_errors=cv,reference_clock_errors=rc,
                compares=cases,reduced_rate_qualified=all(max(v['axial_errors'].values())<=.10 for v in cases.values()))
def read(S,name):
    f=np.load(S/(name+'.npz'));a=f['trace'];code=int(f['event'])
    valid=a[:-1] if code in (1,2) else a
    return f,a,valid,code
def cmp(x,y):
    # x is the finer/reference series; compare EVERY common valid saved time of y.
    yy=y[y[:,0]<=x[-1,0]+1e-10];z={}
    for col,name in [(3,'max_gap'),(2,'min_chamber'),(4,'net_volume')]:
        xp=np.interp(yy[:,0],x[:,0],x[:,col]);da=abs(yy[:,col]-xp)
        z[name]=dict(max_abs=da.max(),max_fraction_of_tolerance=np.max(da/np.maximum(.01,.05*abs(xp))))
    return z
def panel(S,direct):
    names=['pressure','combined'] if direct else ['prescribed','pressure','exterior','combined','stiffer_chamber','equal_head']
    prefix='direct_' if direct else '';out={};dec={}
    for arm in names:
        rows={};rr={}
        for lv in ['coarse','middle','fine','clock']:
            f,a,valid,code=read(S,prefix+lv+'_'+arm);rr[lv]=(a,valid,code)
            assert np.isfinite(a).all() and np.all(valid[:,1:3]>0)
            dt=np.diff(a[:,0]);integ=dt@a[1:,10 if direct else 11]
            assert abs(integ-a[-1,4])<1e-9
            # Rightward flow at either end; unknown shoulder-storage changes cancel
            # only when both sides are included in the reduced traces' port flows.
            if not direct:
                nbal=max(np.max(abs(a[:,5]-a[0,5]+np.r_[0,np.cumsum(dt*a[1:,9])])),np.max(abs(a[:,6]-a[0,6]-np.r_[0,np.cumsum(dt*a[1:,10])])))
                assert nbal<1e-9
            else:nbal=None
            rows[lv]=dict(event=EVENTS[code],end=a[-1,0],last_valid=valid[-1,0],minimum_valid_clearance=valid[:,1].min(),endpoint_clearance=a[-1,1],
                minimum_inventory=a[:,2].min(),max_aperture=a[:,3].max(),net_transfer=a[-1,4],max_budget=a[:,12].max(),
                max_outer_displacement=valid[:,-1 if direct else 17].max(),cumulative_ports_direct_only=a[-1,13] if direct else None,
                peak_port_inventory_discrepancy=a[:,13].max() if direct else nbal,
                max_work_residual=float(f['max_power']) if direct else None)
            assert np.min(a[1:,14 if direct else 15])>=-1e-9 and a[:,12].max()<1e-8
        pairs=[('fine','middle'),('clock','middle' if direct else 'fine')]
        comps={f'{i}_{j}':cmp(rr[i][1],rr[j][1]) for i,j in pairs}
        decision=dict(same_class=len({v['event'] for v in rows.values()})==1,timing=all(abs(rows[i]['end']-rows[j]['end'])<=.1000001 for i,j in pairs))
        for pair,val in comps.items():
            decision[pair]=all(val[k]['max_fraction_of_tolerance']<=1 for k in (('max_gap','min_chamber') if direct else val.keys()))
        if direct:
            decision['port_inventory_agreement']=all(v['peak_port_inventory_discrepancy']<=.02*max(.1,abs(v['net_transfer'])) for k,v in rows.items() if k in ('fine','clock'))
            decision['dissipation_work']=max(v['max_work_residual'] for v in rows.values())<1e-8
        out[arm]=dict(rows=rows,common_valid_refinement=comps,checks=decision)
        dec[arm]=all(decision.values())
    return dict(arms=out,qualified_by_arm=dec)
def reciprocity():
    # Check exact virtual work of the area derivative against a differential of actual water storage.
    rg=np.random.default_rng(42);n=16;m=32;ds=2/m
    h=rg.uniform(.05,.3,(n+1,m+1));h[:,[0,-1]]=0;r=rg.uniform(.7,1.05,(n+1,2));p=rg.normal(size=n+1)
    uh=rg.normal(size=h.shape);uh[:,[0,-1]]=0;ur=rg.normal(size=r.shape)
    wx=np.full(n+1,2/n);wx[[0,-1]]=1/n+.75
    def volume(H,R):
        return sum(np.trapezoid(H[:,j*m//2:j*m//2+m//2+1],dx=ds,axis=1)*R[:,j] for j in (0,1))
    u=1e-5; numeric=(p*wx)@((volume(h+u*uh,r+u*ur)-volume(h-u*uh,r-u*ur))/(2*u))
    s=np.linspace(-1,1,m+1);rad=np.where(s[None,:]<0,r[:,:1],r[:,1:]);rad[:,m//2]=r.mean(1)
    mech=(p*wx)@(np.sum(rad*uh,axis=1)*ds+sum(np.trapezoid(h[:,j*m//2:j*m//2+m//2+1],dx=ds,axis=1)*ur[:,j] for j in (0,1)))
    assert abs(numeric-mech)<1e-8;return abs(numeric-mech)
def plot(S,fl):
    fig,(a,b,c)=plt.subplots(1,3,figsize=(12.8,4.1),constrained_layout=True)
    x=np.arange(2);q=[fl['compares'][kk+'_moving']['stokes']['flow'] for kk in ['opening','release']]
    a.bar(x-.18,[y[0] for y in q],.36,color='#28688c',label='From left into neck')
    a.bar(x+.18,[-y[2] for y in q],.36,color='#b75a27',label='From right into neck');a.axhline(0,color='.5',lw=.8)
    a.set(xticks=x,xticklabels=['Opening\n2 s','After release\n7.05 s'],ylabel='Flow into neck (µm³/s)',title='Equal pressures at the ports')
    colors=['#a4462f','#007365']
    for color,arm in zip(colors,['pressure','combined']):
        nm='Pressure alone' if arm=='pressure' else 'Pressure + elastic exterior'
        for prefix,ls,alpha in [('direct_','-',1.),('','--',.7)]:
            _,z,_,ev=read(S,prefix+'fine_'+arm)
            for ax,j in [(b,1),(c,2)]:
                ax.plot(z[:,0],z[:,j],c=color,ls=ls,alpha=alpha,label=nm if prefix else None)
                if ev:ax.scatter(z[-1,0],z[-1,j],color=color,marker='x' if ev==1 else 'o',s=30)
    for ax,lab,titl in [(b,'Thinnest dry margin (µm)','Does the seal hold?'),(c,'Smaller chamber (µm³)','Does the donor empty?')]:
        ax.axhline(0,c='.45',lw=.8);ax.axvline(7,ls=':',c='.5',lw=.9);ax.set(xlabel='Synthetic time (s)',ylabel=lab,title=titl,xlim=(2,7.5))
    for ax in [a,b,c]:ax.spines[['right','top']].set_visible(False)
    a.legend(fontsize=8,frameon=False);b.legend(fontsize=8,frameon=False);c.text(.95,.11,'Solid: 3D Stokes\nDashed: axial model',transform=c.transAxes,ha='right',fontsize=8)
    fig.savefig(S/'pressure_and_seal.png',dpi=160);plt.close(fig)
if __name__=='__main__':
    S=Path(sys.argv[1]);ensure(S);flow_report=flow(S);ax=panel(S,False);dr=panel(S,True)
    put(S/'verification.json',dict(flow=flow_report,reduced=ax,direct=dr,area_pressure_virtual_work_error=reciprocity()))
    plot(S,flow_report)
