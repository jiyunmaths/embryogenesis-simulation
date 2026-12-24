"""Score the locked windows plus the separately labeled budget diagnostic."""
from study import *
def first(cond):
    k=np.flatnonzero(cond);return int(k[0]) if len(k) else None
def by_time(a,t):
    return a[np.isclose(a[:,0],t,rtol=0,atol=1e-8)][0]
def measure(t,p,time):
    a=by_time(t,time);b=by_time(p,time);g=.5*(b[1]+b[3]);g0=.5*(p[0,1]+p[0,3])
    return dict(time=time,left_volume=a[2],right_volume=a[3],peak_gap=a[7],min_area=a[6],mid_area=a[22],through_transfer=a[4],gross_mid_transfer=a[5],path=bool(a[10]),dry_sites=int(a[8]),dry_area=a[9],clearance=a[1],conductance=g,relative_conductance=g/g0,moving_flux_L_mid_R=a[11:14],port_error=a[14],port_tolerance=.02*max(a[5],.1))
def analyze(S):
    rep={};data={};pairs={};diag=json.loads((S/'budget_diagnostic.json').read_text())
    for lab in labs:
        a=np.load(S/(lab+'.npz'));t,p=a['trace'],a['probes'];data[lab]=(t,p)
        dt=a['grid'][3];res=json.loads((S/(lab+'.json')).read_text());g=(p[:,1]+p[:,3])/2;g/=g[0]
        i=first(t[:,8]>0);ia=first(t[:,9]>0);dc=first(t[:,10]==0)
        def br(idx):return None if idx is None else [t[max(0,idx-1),0],t[idx,0]]
        thresh={}
        for val in [.001,.0001]:
            j=first((g[:-1]<val)&(g[1:]<val));thresh[str(val)]=None if j is None else [p[j,0],p[j+1,0]]
        y=np.diff(t[:,0],prepend=t[0,0])[:,None]*t[:,[11,13]]
        e=t[0,2:4]+np.cumsum(y,axis=0)*[-1,1]-(t[:,23:25]-t[0,23:25])-t[:,2:4]
        np.testing.assert_allclose(abs(e).max(axis=1),t[:,14],rtol=0,atol=4e-12)
        bad=first(t[:,14]>.02*np.maximum(.1,t[:,5]))
        times=[v for v in [7,7.5,8.,12.,16.] if v<=t[-1,0]]
        rep[lab]=dict(grid=a['grid'],**res,first_touch=br(i),first_dry_face=br(ia),first_disconnection=br(dc),two_probes_below=thresh,
              first_failed_water_audit=br(bad),max_port_error=t[:,14].max(),max_port_error_fraction=(t[:,14]/np.maximum(.1,t[:,5])).max(),
              water_exact_relative=t[:,15].max(),max_virtual_work_relative=t[:,17].max(),min_dissipation_after_start=t[1:,16].min(),
              max_remesh_water_error=t[:,20].max(),max_tensile_reaction_Pa=t[:,19].max(),minimum_clearance=t[:,1].min(),minimum_chamber=t[:,2:4].min(),
              max_static_port_imbalance_relative_to_start=max(abs(p[:,1]-p[:,3]))/abs(p[0,1]),windows=[measure(t,p,v) for v in times])
    for x,y in [('middle','fine'),('middle','clock')]:
        sub={}
        tx,px=data[x];ty,py=data[y];mt=min(tx[-1,0],ty[-1,0]);common=np.intersect1d(px[:,0],py[:,0]);common=common[common<=mt]
        fields=dict(left_volume=.01,right_volume=.01,through_transfer=.01,peak_gap=.01,min_area=.01,relative_conductance=.001)
        for f,floor in fields.items():
            rows=[]
            for tt in common:
                a=measure(tx,px,tt)[f];b=measure(ty,py,tt)[f]
                tol=max(floor,.05*max(abs(a),abs(b)));rows.append((float(tt),abs(a-b),tol))
            sub[f]={'at_7p5':next(dict(difference=d,allowed=tol,passed=d<=tol) for tt,d,tol in rows if tt==7.5),
                    'first_failed':next((tt for tt,d,tol in rows if d>tol),None),'n_failed':sum(d>tol for tt,d,tol in rows),'n_compared':len(rows)}
        tx1=rep[x]['first_touch'][1];ty1=rep[y]['first_touch'][1]
        sub['touch_time_agrees']=abs(tx1-ty1)<=.1000001;sub['threshold_times_agree']={}
        for kk in ['0.001','0.0001']:
            g0=rep[x]['two_probes_below'][kk][0];g1=rep[y]['two_probes_below'][kk][0];sub['threshold_times_agree'][kk]=abs(g0-g1)<=.1000001 if max(g0,g1)<=8 else abs(g0-g1)<=.2500001
        pairs[x+'_'+y]=sub
    result=dict(registration=sha(HERE/'protocol.md'),manufactured=json.loads((S/'checks.json').read_text()),runs=rep,refinement=pairs,posthoc_7p5_water_decomposition=diag)
    put(S/'verification.json',result);return result,data
def figure(data,out):
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,(a,b,c)=plt.subplots(1,3,figsize=(12,3.65),layout='constrained')
    for lab,color,style in [('coarse','#8a969e',':'),('middle','#d07036','-'),('clock','#8459a2','--'),('fine','#126a78','-')]:
        t,p=data[lab];g=(p[:,1]+p[:,3])/(p[0,1]+p[0,3])
        a.plot(t[:,0],t[:,6],style,c=color,label=lab,linewidth=1.6);i=first(t[:,8]>0)
        if i is not None:a.plot(*t[i,[0,6]],'o',ms=5,c=color)
        b.semilogy(p[:,0],g,style,c=color,linewidth=1.6)
        c.plot(t[:,0],100*t[:,14]/np.maximum(.1,t[:,5]),style,c=color,linewidth=1.6)
    a.set(xlim=(7,8.02),title='First wall contact',ylabel='Smallest wet section (µm²)');a.legend(frameon=False,fontsize=8)
    b.set(title='Unit pressure difference',ylabel='Conductance / starting conductance',ylim=(1e-11,2))
    for threshold in [.001,.0001]:b.axhline(threshold,color='#888',linewidth=.8,linestyle=':')
    c.set(title='Independent chamber check',ylabel='Discrepancy (% of audit scale)');c.axhline(2,color='#323232',linestyle=':',linewidth=1)
    for ax in (a,b,c):ax.set_xlabel('Time (synthetic seconds)');ax.spines[['top','right']].set_visible(False)
    fig.savefig(out,dpi=155);plt.close(fig)
if __name__=='__main__':
    S=Path(sys.argv[1]);result,data=analyze(S);figure(data,S/'unloading.png')
