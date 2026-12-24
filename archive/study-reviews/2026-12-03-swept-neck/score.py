"""Independent readout of the full trajectories. Explicitly distinguish fitted and held-out sections."""
from kernel import *
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def score(S):
    result={};arr={};compare={}
    for lab in ('base','end2','end3','clock'):
        z=np.load(S/(lab+'.npz'));t=z['trace'];dt=float(z['dt']);x=z['x'];n=len(x)-1;P=z['probe'];Q=z['section_rate'];C=z['cut_rate'];V=t[:,1:3];G=(P[:,0]+P[:,n])/2
        assert np.all(np.isfinite(t)) and len(t)==round((t[-1,0]-7)/dt)+1 and np.allclose(np.diff(t[:,0]),dt,rtol=0,atol=1e-9)
        # Use all rate records and snapshot volumes for an independent cumulative check.
        cum=np.cumsum(dt*Q,axis=0);cut=np.cumsum(dt*C,axis=0)
        sn=[];sh=[]
        for h,r in zip(z['h'],z['r']):
            L=Grid(x,z['s'],int(z['k']));w=Wet(L,h);geo=Geometry(w,h,r)
            sn.append(geo.stores);sh.append(geo.sh)
        ii=np.rint((z['shape_time']-7)/dt).astype(int);sh=np.array(sh);sn=np.array(sn)
        from_ports=t[0,1:3]+cum[ii][:,[0,-1]]*[-1,1]-(sh-sh[0])
        from_mid=t[0,1:3]+cum[ii,n//2,None]*[-1,1]-(sn-sn[0])
        np.testing.assert_allclose(from_ports,V[ii],atol=3e-10,rtol=0);np.testing.assert_allclose(from_ports-from_mid,t[ii,6:8],atol=3e-10,rtol=0)
        hset=z['shape_time'];windows=[]
        for it,(tt,q,g) in enumerate(zip(z['probe_time'],P,G)):
            i=int(np.rint((tt-7)/dt));v=t[i];res=q[n+1:]-g;j=int(np.argmax(abs(res)))
            windows.append(dict(t=tt,conductance=g,G_over_start=g/G[0],directly_measured_mesh_flux=q[:n+1],independent_half_flux=q[n+1:],max_mesh_abs=max(abs(q[:n+1]-g)),max_half_abs=abs(res[j]),max_half_relative=abs(res[j])/max(abs(g),1e-300),passed_mesh=bool(max(abs(q[:n+1]-g))<=max(.05*abs(g),1e-12)),passed_half=bool(abs(res[j])<=max(.05*abs(g),1e-12)),worst_x=.5*(x[j]+x[j+1]),wet_path=bool(v[18]),dry_projected_area=v[20],left_right_wet_sites=v[22:24],left_right_max_gap=v[24:26],left_right_area=v[26:28],chambers=v[1:3],net_mid_volume=v[4],min_exterior_margin=v[21]))
        ind=z['cut_budget'];k,j=np.unravel_index(np.argmax(abs(ind)),ind.shape)
        result[lab]=dict(grid=[n,len(z['s'])-1,int(z['k'])],axial_end_spacing=x[1]-x[0],transverse_end_spacing=z['s'][1]-z['s'][0],dt=dt,last_time=t[-1,0],reason=json.loads((S/(lab+'_status.json')).read_text())['reason'],initial_total_change=V[0].sum()+t[0,29]+.75*sum(t[0,26:28])-12,
            chamber_discrepancy=float(abs(t[:,6:8]).max()),chamber_max_fraction=max(np.max(abs(t[:,6:8]),axis=1)/np.maximum(.1,t[:,3])),
            independent_total_residual=max(t[:,5]),mesh_cut_cumulative_error=max(t[:,8]),mid_slab_cumulative_error=abs(ind[k,j]),mid_slab_max_fraction=max(t[:,9]/np.maximum(.1,t[:,3])),worst_accumulated_cut_x=.5*(x[j]+x[j+1]),worst_accumulated_cut_t=t[k,0],instantaneous_heldout_rate_error=max(t[:,10]),per_cut_max_cumulative=abs(ind).max(axis=0),
            chamber_budget_passes_every_step=bool(np.all(np.max(abs(t[:,6:8]),axis=1)<=.02*np.maximum(.1,t[:,3]))), independent_cut_budget_passes_every_step=bool(np.all(t[:,9]<=.02*np.maximum(.1,t[:,3]))), first_independent_cut_budget_failure=next((float(u[0]) for u in t if u[9]>.02*max(.1,u[3])),None), max_perstep_sum_abs_sweep_verification=max(t[:,11]),max_remesh_change=max(t[:,12]),max_metric_iteration_error=max(t[:,13]),max_linear_residual=max(t[:,16]),min_chamber=V.min(),
            min_clearance=t[:,21].min(),ever_disconnected=bool(np.any(t[:,18]==0)),dry_area_max=max(t[:,20]),first_contact=float(t[t[:,19]>0,0][0]) if any(t[:,19]>0) else None,windows=windows)
        arr[lab]=(t.copy(),z['probe_time'].copy(),G.copy(),np.array([r['max_half_relative'] for r in windows]))
    for a,b in [('base','end2'),('end2','end3'),('end2','clock')]:
        A=result[a]['windows'][-1];B=result[b]['windows'][-1];cmp={}
        for nm in ['conductance','left_right_area','left_right_max_gap','chambers']:
            v=np.atleast_1d(A[nm]);u=np.atleast_1d(B[nm]);cmp[nm]=(abs(u-v)/np.maximum(np.maximum(abs(v),abs(u)),1e-300)).tolist()
        compare[a+'_vs_'+b]=dict(time=[A['t'],B['t']],relative_to_larger=cmp)
    put(S/'verification.json',dict(runs=result,endpoint_comparisons=compare));return arr
def fig(S,arr):
    f,axs=plt.subplots(1,3,figsize=(12.2,3.7),layout='constrained');a,b,c=axs
    for lab,col,sty in [('base','#78858b',':'),('end2','#cc793e','-'),('end3','#007978','-'),('clock','#87599d','--')]:
        t,pt,g,e=arr[lab]
        lab2={'base':'Original mesh','end2':'Ends ×2','end3':'Ends ×3','clock':'Ends ×2, half timestep'}[lab]
        a.semilogy(t[:,0],np.maximum(1e-15,t[:,26:28].min(axis=1)),sty,color=col,label=lab2)
        b.semilogy(pt,np.maximum(1e-18,abs(g)),sty,color=col,marker='.',ms=6)
        c.semilogy(pt,np.maximum(.001,100*e),sty,color=col,marker='.',ms=6)
    a.set(title='Narrowest end aperture',ylabel='End area (µm²)');b.set(title='Stationary pressure probe',ylabel='End flow under 1 Pa (µm³/s)');c.set(title='Independent halfway cuts',ylabel='Largest departure from end rate (%)');c.axhline(5,ls=':',color='#343434');a.legend(fontsize=8,frameon=False)
    for ax in axs:ax.set_xlabel('Time (synthetic seconds)');ax.spines[['top','right']].set_visible(False)
    f.savefig(S/'flow_and_aperture.png',dpi=155);plt.close(f)
if __name__=='__main__':
    S=Path(sys.argv[1]);a=score(S);fig(S,a)
