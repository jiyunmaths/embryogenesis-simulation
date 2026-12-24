"""Same independent amount equations and solvers, with declared assay counts."""
import time
import traceback
import numpy as np
from run import R
read,write,sha,logerr,now,REF,birth=R.read,R.write,R.sha,R.logerr,R.now,R.REF,R.birth

def solve(job, SOURCE, DEST, integrate):
    p=read(DEST/'protocol.json');c=p['chemistry'];lim=p['limits'];src=SOURCE/job['source'];folder=DEST/job['key']
    folder.mkdir();begin=time.monotonic()
    try:
        history=read(src/'history.json');events=read(src/'events.json');mechanics=read(src/'mechanical-events.json')
        with np.load(src/'native-geometry.npz') as z:arrays=dict(z)
        geos=[REF.Geometry(arrays,i) for i in range(len(events)+1)];maps=[REF.transfer(e) for e in mechanics]
        assert len(events)==len(mechanics)==job['event_count'] and len(history)==job['observation_count']
        for i,(e,m,T) in enumerate(zip(events,mechanics,maps)):
            assert e['time']==m['time']==geos[i].t[-1]==geos[i+1].t[0] and e['parent']==m['parent']
            assert e['ids_before']==geos[i].ids and e['ids_after']==geos[i+1].ids
            np.testing.assert_array_equal(T,e['transfer'])
            np.testing.assert_array_equal(e['volumes_before'],geos[i].v[-1]);np.testing.assert_array_equal(e['volumes_after'],geos[i+1].v[0])
        records=[dict(time=h['time'],ids=h['ids'],values=np.array(h['paths']['2']['concentrations'])[0]) for h in history]
        for e in events:
            for side in ('before','after'):
                values=np.array(e['paths']['2'][side])[0]/REF.scales(np.array(e['volumes_'+side]),c['eta']).reshape(3,-1)
                records.append(dict(time=e['time'],ids=e['ids_'+side],values=values))
        initial=np.array(history[0]['paths']['2']['amounts'])[0].ravel();state=np.r_[initial,0.,0.,0.]
        initial_ligand=initial[2:].sum();q=np.array(history[0]['q']);u=np.array(history[0]['u'])
        native={};samples=[];errors=dict(online=0.,budget=0.,event=0.,birth=0.,volume=0.);stats=np.zeros(3,dtype=np.int64)
        for epoch,geo in enumerate(geos):
            n=len(geo.ids)
            states,internal,counts=integrate(geo,state,q,u,c,job['method'],job['rtol'],job['atol'],job['max_step']);stats+=counts
            for values in (states,internal):
                if not np.isfinite(values).all() or np.any(values[:,:-3]<=0):
                    raise FloatingPointError('Nonpositive/nonfinite independent state')
                production,bulk,uptake=values[:,-3:].T
                denominator=np.maximum(1.,np.maximum(initial_ligand,np.maximum(abs(production),abs(bulk)+abs(uptake))))
                errors['budget']=max(errors['budget'],float((abs(values[:,2*n:3*n].sum(1)-initial_ligand-production+bulk+uptake)/denominator).max()))
            native[f'times_{epoch}']=geo.t;native[f'ids_{epoch}']=np.array(geo.ids);native[f'amount_states_{epoch}']=states
            for record in records:
                if record['ids']!=geo.ids:continue
                i=int(np.argmin(abs(geo.t-record['time'])));assert abs(geo.t[i]-record['time'])<1e-9
                y=(states[i,:3*n]/REF.scales(geo.v[i],c['eta'])).reshape(3,n)
                errors['online']=max(errors['online'],logerr(y,record['values']))
                samples.append(dict(time=record['time'],ids=geo.ids,concentrations=y.tolist(),budget=states[i,-3:].tolist()))
            state=states[-1].copy()
            if epoch<len(events):
                np.testing.assert_allclose(q,events[epoch]['q_before'],rtol=0,atol=1e-13)
                np.testing.assert_allclose(u,events[epoch]['u_before'],rtol=0,atol=1e-13)
                state,q,u,err=birth(state,maps[epoch],geo.v[-1],geos[epoch+1].v[0],q,u,c['eta'])
                for k,v in err.items():errors[k]=max(errors[k],v)
                np.testing.assert_allclose(q,events[epoch]['q_after'],rtol=0,atol=1e-13)
                np.testing.assert_allclose(u,events[epoch]['u_after'],rtol=0,atol=1e-13)
            write(folder/'progress.json',dict(epoch=epoch+1,epochs=len(geos),time=float(geo.t[-1]),seconds=time.monotonic()-begin,updated_utc=now()))
        assert len(samples)==len(records)==len(history)+2*len(events)
        np.savez_compressed(folder/'native.npz',**native);write(folder/'samples.json',samples)
        bounds=dict(online=lim['online_reference_log'],budget=lim['continuous_budget'],event=lim['event_budget'],birth=lim['birth_log'],volume=lim['event_volume_adjustment'])
        checks={k:errors[k]<v for k,v in bounds.items()}
        result=dict(job=job,complete=True,passed=all(checks.values()),errors=errors,checks=checks,nfev=int(stats[0]),njev=int(stats[1]),nlu=int(stats[2]),
            matched_records=len(samples),epochs=len(geos),native_knots=sum(len(g.t) for g in geos),seconds=time.monotonic()-begin,completed_utc=now(),
            files={f:sha(folder/f) for f in ('native.npz','samples.json')})
        write(folder/'result.json',result);return result
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),seconds=time.monotonic()-begin,updated_utc=now()))
        raise

