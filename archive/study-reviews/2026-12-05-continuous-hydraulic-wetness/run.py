"""Continuous reservoir wetness and finite-time, conservatively funded films."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import hashlib
import importlib.util
import inspect
import json
from pathlib import Path
import shutil
import sys
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components,dijkstra

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/"2026-12-05-common-state-hydraulic-refinement"
PIN="705ba53c6033da0e59b806b2b117b0f1b487d4647e7397d0fc005aa489f6f408"
if hashlib.sha256((SOURCE/"run.py").read_bytes()).hexdigest()!=PIN:
    raise ValueError("Common replay changed")
spec=importlib.util.spec_from_file_location("wetness_common_replay",SOURCE/"run.py")
common=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=common
spec.loader.exec_module(common)
persistent=common.persistent
donor=persistent.donor
engine=donor.engine
physical=engine.physical
HC=engine.ENTRY
STEPS=(.005,.0025,.00125,.000625,.0003125)
EXTRA=(.00015625,.000078125)
REPORT=.001
ACTIVE=None
BASE_RECORDER=persistent.Recorder


def initialize():
    for name in ("inputs.json","common_state.pkl"):
        path=HERE/name
        if not path.exists(): shutil.copy2(SOURCE/name,path)
        assert common.digest(path)==common.digest(SOURCE/name)
    (HERE/"replay/fixtures").mkdir(parents=True,exist_ok=True)


def wetness(v,v0):
    return np.maximum(v,0.)/(np.maximum(v,0.)+v0)


def head(v,v0):
    v=np.maximum(v,0.)
    return donor.prior.LAPLACE*v/(v+v0)**(4./3.)


def port_network(n,edge,c,k,pressure):
    """Passive resistor network with smooth finite reservoir ports."""
    p=pressure.copy()
    response=np.eye(n)
    pairs=[]
    mobility=[]
    used=c>0.
    if not used.any(): return p,response,np.empty((0,2),dtype=int),np.empty(0)
    ends=edge[used]
    values=c[used]
    one=coo_matrix((values,(ends[:,0],ends[:,1])),shape=(n,n)).tocsr()
    adjacency=one+one.T
    _,labels=connected_components(adjacency,directed=False)
    for lab in np.unique(labels[ends.ravel()]):
        ids=np.flatnonzero(labels==lab)
        local=adjacency[ids][:,ids].toarray()
        ki=k[ids]
        if not np.any(ki>0.):
            p[ids]=0.; response[np.ix_(ids,ids)]=0.
            continue
        matrix=np.diag(local.sum(axis=1)+ki)-local
        scale=np.diag(matrix)
        B=np.linalg.solve(matrix/scale[:,None],np.diag(ki)/scale[:,None])
        if not np.isfinite(B).all() or B.min() < -1e-8:
            raise ValueError("Nonpassive port response")
        response[np.ix_(ids,ids)]=B
        p[ids]=B@pressure[ids]
        coupling=ki[:,None]*B
        conductance=np.maximum(0.,.5*(coupling+coupling.T))
        a,b=np.triu_indices(len(ids),1)
        good=conductance[a,b]>0.
        pairs.extend(np.column_stack((ids[a[good]],ids[b[good]])).tolist())
        mobility.extend(conductance[a[good],b[good]].tolist())
    return p,response,np.asarray(pairs,dtype=int).reshape(-1,2),np.asarray(mobility)


def exchange(edges,mobility,pressure,free,bulk,native,floor,dt):
    a,b=edges.T
    drop=pressure[a]-pressure[b]
    up=np.where(drop>=0.,a,b)
    down=np.where(drop>=0.,b,a)
    want=dt*mobility*abs(drop)
    out=np.bincount(up,want,minlength=len(free))
    scale=np.minimum(1.,np.divide(np.maximum(0.,free+native[:,0]),out,
                                  out=np.ones(len(free)),where=out>0.))
    amount=want*scale[up]
    concentration=(bulk[:,1]+native[:,1]+floor)/(bulk[:,0]+native[:,0]+floor)
    salt=amount*concentration[up]
    delta=np.column_stack([np.bincount(down,x,minlength=len(free))-
                           np.bincount(up,x,minlength=len(free)) for x in (amount,salt)])
    return delta,amount,float(scale.min(initial=1.))


def native_rates(model,g,fluid,free,pressure,mobility,clearance,row,stress,seal,dt,coverage):
    """Prior membrane/slit flux, with fractional rather than reported wetness."""
    owned,salt=fluid.T
    c=(salt+model.FILM)/(owned+model.FILM)
    mechanical=(row["load"]>1.-.85*stress).astype(float)
    eligible=mechanical+(1.-mechanical)*coverage
    face=g.areas*eligible
    seal_factor=float(model.ref.smoothstep01((seal-model.ref.S_SEAL)/model.ref.DELTA_S_SEAL))
    drive=.8*face/max(face.sum(),1e-15)*(c-1.-pressure)
    inlet=np.maximum(drive,0.)
    outlet=-np.minimum(drive,0.)*free/(free+model.FILM)
    leak=(2.*np.clip(-clearance/.02,0.,1.)+2.*g.rim*(1.-seal_factor))*free
    ions=.18*np.minimum(face/np.median(g.areas),1.)*(1.-c+1.10*seal_factor*row["supply"])
    a,b=g.edge.T
    drop=pressure[a]-pressure[b]
    up=np.where(drop>=0.,a,b)
    down=np.where(drop>=0.,b,a)
    flow=abs(drop)*eligible[down]*free[up]/(free[up]+model.FILM)
    eq=(mobility+.08*model.ref.SLIT_CONDUCTANCE_SCALE*g.length/.1)*flow
    discharge=np.bincount(up,eq,minlength=len(free))+outlet+leak
    limiter=np.minimum(1.,free/np.maximum(dt*discharge,1e-30))
    eq*=limiter[up]
    bath=inlet-(outlet+leak)*limiter
    ions-=c*leak*limiter
    q=np.copysign(mobility*flow*limiter[up],drop)
    def difference(x,external):
        return external+np.bincount(down,x,minlength=len(free))-np.bincount(up,x,minlength=len(free))
    return np.column_stack((dt*difference(eq,bath),dt*difference(c[up]*eq,ions))), \
        dt*np.array([bath.sum(),ions.sum()]),q,float(limiter.min(initial=1.))


class Network(engine.Network):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        scale=physical.RADIUS/(np.cbrt(3.*self.g.dry_volume/(4.*np.pi))/self.geo.R0)
        self.v0=self.g.areas*scale**2*HC/donor.prior.WATER
        assert (self.v0>0.).all()
        self.reference_c=np.divide(HC**3,self.inverse_mobility,
                                   out=np.zeros(len(self.g.edge)),where=self.safe)
        self.port_reference=np.bincount(self.g.edge.ravel(),
                                         np.repeat(self.reference_c,2),minlength=len(self.g.pairs))
        self.critical={"/".join(key):self.g.pairs.index(key) for key in
                       (("000110","001100"),("000001","001100")) if key in self.g.pairs}
        self.gamma=np.ones(len(self.g.pairs))

    def recover(self,owned,t):
        # Only exact dryness disables native geometric eligibility. Reporting
        # and topology retention retain their separately declared cutoffs.
        with patch.object(self.geo,"WET",np.nextafter(0.,1.)):
            result=super().recover(owned,t)
            if self.route_tick is not None and self.route_tick>self.motion.last_rank:
                leader=self.select_routes(result[0])
                self.motion.choices.append(dict(t=t,lead=leader,renewed=True,
                                                paths=len(self.motion.plan),intact=self.connected_routes))
                self.motion.last_rank=self.route_tick
                result=super().recover(owned,t)
            return result

    def advance(self,*args):
        with patch.object(self.geo,"WET",np.nextafter(0.,1.)):
            return super().advance(*args)

    def select_routes(self,free):
        n=len(free)
        target=int(np.argmax(free))
        allowed=self.safe
        edge=self.g.edge[allowed]
        cost=1./self.reference_c[allowed]
        graph=coo_matrix((cost,(edge[:,0],edge[:,1])),shape=(n,n)).tocsr()
        distance,parent=dijkstra(graph+graph.T,directed=False,indices=target,return_predecessors=True)
        # Fixed-time route ranking uses nominal wall tension; actual port,
        # membrane, slit and wall-driving pressures all include gamma.
        pressure=head(free,self.v0)
        score=np.divide(np.maximum(0.,pressure-pressure[target])*wetness(free,self.v0),distance,
                        out=np.zeros(n),where=(distance>0.)&np.isfinite(distance))
        index={tuple(sorted(pair)):i for i,pair in enumerate(self.g.edge)}
        plan=[]
        for source in np.argsort(-score,kind="stable")[:self.motion.cap]:
            if score[source]<=0.: continue
            chain=[]; node=int(source)
            while node!=target:
                before=int(parent[node])
                if before<0: raise ValueError("Missing continuous route")
                chain.append(self.keys[index[tuple(sorted((node,before)))]])
                node=before
            plan.append((self.g.pairs[source],chain))
        self.motion.plan=plan
        old=self.inventory
        self.configure()
        self.motion.released+=max(0.,old-self.inventory)
        return self.g.pairs[target]

    def state(self,free,clear):
        ix=self.active_edges
        h=self.bank[ix,0]/self.cross_area[ix]
        c=np.zeros(len(self.g.edge))
        c[ix]=h**3/self.inverse_mobility[ix]
        pressure=self.gamma*head(free,self.v0)
        k=self.port_reference*wetness(free,self.v0)
        p,response,pairs,mobility=port_network(len(free),self.g.edge,c,k,pressure)
        a,b=pairs.T
        flux=mobility*(pressure[a]-pressure[b])
        port_flux=np.bincount(a,flux,minlength=len(free))-np.bincount(b,flux,minlength=len(free))
        self.port_error=float(abs(port_flux-k*(pressure-p)).max(initial=0.))
        if self.port_error>1e-8: raise ValueError(("Reservoir port residual",self.port_error))
        self.diagnostic=(int(np.count_nonzero(h)),self.inventory,self.inventory,self.connected_routes)
        self.gap_stats=(1000.*float(h.max(initial=0.)),1000.*float(np.median(h)) if len(h) else 0.,
                        float(np.max(h/self.width[ix],initial=0.)),self.connected_routes,
                        float(self.load[ix].max(initial=0.)))
        return pairs,mobility,pressure,h,p,response

    def change(self,h,p,response,free,fluid,delta,floor,dt):
        ix=self.active_edges
        if not len(ix) or dt==0.: return
        ends=self.g.edge[ix]
        mean=p[ends].mean(axis=1)
        coefficient=dt*donor.prior.CLOCK*(h+HC)**3/(3.*physical.VISCOSITY*self.length[ix]**2)
        candidate=np.maximum(0.,(h+coefficient*(mean-self.load[ix]))/(1.+coefficient*self.stiffness[ix]))
        candidate=np.minimum(candidate,self.max_gap[ix])
        target=candidate*self.cross_area[ix]
        old=self.bank[ix].copy()
        factor=np.divide(target,old[:,0],out=np.ones(len(ix)),where=old[:,0]>0.)
        self.bank[ix]*=np.minimum(1.,factor)[:,None]
        released=old-self.bank[ix]
        self.motion.released+=float(released[:,0].sum())
        released_owned=engine.sparse.owners(ends,released,len(free))
        remaining=fluid+delta-engine.sparse.owners(self.g.edge,self.bank,len(free))
        concentration=(remaining[:,1]+floor)/(remaining[:,0]+floor)
        pressure=self.gamma*head(free,self.v0)
        weights=.5*(response[ends[:,0]]+response[ends[:,1]])*pressure[None,:]
        normalization=weights.sum(axis=1)
        weights=np.divide(weights,normalization[:,None],out=np.zeros_like(weights),where=normalization[:,None]>0.)
        request=np.maximum(0.,target-self.bank[ix,0])[:,None]*weights
        demand=request.sum(axis=0)
        available=np.maximum(0.,free+delta[:,0]+released_owned[:,0])
        scale=np.minimum(1.,np.divide(available,demand,out=np.ones_like(available),where=demand>0.))
        allocated=request*scale[None,:]
        water=allocated.sum(axis=1)
        salt=allocated@concentration
        amount=np.column_stack((water,salt))
        withdrawn=np.column_stack((allocated.sum(axis=0),(allocated*concentration).sum(axis=0)))
        self.bank[ix]+=amount
        delta+=engine.sparse.owners(ends,amount,len(free))-withdrawn
        self.motion.charged+=float(water.sum())
        self.refresh_storage()


class Recorder(BASE_RECORDER):
    def individual(self,g,t,owned,free,clear,wet):
        return super().individual(g,t,owned,free,clear,free>=self.motion.report_cutoff)


class Motion(persistent.Motion):
    def __init__(self,*args):
        global ACTIVE
        super().__init__(*args)
        ACTIVE=self
        self.report_cutoff=REPORT
        self.record=Recorder(self)
        self.guard_rates=[]
        self.maximum_port_error=0.
        self.trial.radius_for_driver=self.shared_pressure

    def shared_pressure(self,model,g,owned,free,rho):
        self.net.gamma=1.+.22*np.asarray(rho)
        if np.any(self.net.gamma<=0.): raise ValueError("Nonpositive wall-tension factor")
        return self.net.gamma*head(free,self.net.v0)/physical.PRESSURE_UNIT

    def graph(self,g,normals,offsets):
        self.bounds=normals.copy(),offsets.copy()
        self.net=Network(g,self.geo,self.neck,normals,offsets,self.intervals,self.modes,self.blocked,motion=self)
        caller=inspect.currentframe().f_back
        self.net.route_tick=(float(np.floor(2.*caller.f_locals["t"]+1e-9)/2.)
                             if caller.f_code.co_name=="hydraulics" else None)
        return self.net

    def rates(self,model,g,fluid,free,pressure,mobility,clearance,row,stress,seal,dt):
        net=self.net
        bulk=fluid-net.held
        native,bath,q,limit=native_rates(model,g,bulk,free,pressure,mobility,clearance,row,stress,seal,dt,wetness(free,net.v0))
        self.native_budget+=bath
        pairs,conductance,pi,h,p,response=net.state(free,clearance)
        extra,amount,limiter=exchange(pairs,conductance,pi,free,bulk,native,model.FILM,dt)
        export=np.maximum(0.,-extra[:,0])
        loss=np.maximum(0.,-native[:,0])
        weight=np.divide(export,export+loss,out=np.zeros_like(export),where=(export+loss)>0.)
        support=export+loss*weight
        concentration=(bulk[:,1]+native[:,1]+model.FILM)/(bulk[:,0]+native[:,0]+model.FILM)
        feed=np.column_stack((support,support*concentration))
        self.pending_feed=feed
        net.net_step=extra[:,0]
        net.dry_step=0.  # Legacy dry-relay counter is not used/reported here.
        self.film_water+=float(amount.sum())
        self.lowest_film_limiter=min(self.lowest_film_limiter,limiter)
        delta=native+extra
        net.change(h,p,response,free,fluid,delta,model.FILM,dt)
        total=feed.sum(axis=0)
        self.injected+=total
        self.added_step=float(total[0])
        self.added_count=int(np.count_nonzero(support))
        self.native_support+=float((loss*weight).sum())
        if self.added_step:
            self.first_feed=net.age if self.first_feed is None else self.first_feed
            self.highest_rate=max(self.highest_rate,self.added_step/dt)
        self.max_donors=max(self.max_donors,self.added_count)
        for i in np.flatnonzero(support):
            key=g.pairs[i]
            self.donor_water[key]=self.donor_water.get(key,0.)+float(support[i])
        delta+=feed
        bath+=total
        self.balance=np.maximum(self.balance,abs(delta.sum(axis=0)-bath))
        self.maximum_port_error=max(self.maximum_port_error,net.port_error)
        self.guard_rates.append(dict(t=net.age,dt=dt,source=float(total[0]),minimum_free=float(free.min()),
                                     film_water=net.inventory,maximum_gap=float(h.max(initial=0.)),
                                     critical_free={name:float(free[i]) for name,i in net.critical.items()}))
        return delta,bath,q,min(limit,limiter)


def task(job):
    global REPORT
    step,cutoff=job
    REPORT=cutoff
    initialize()
    folder=HERE/f"shared-report-{cutoff:g}"
    folder.mkdir(exist_ok=True)
    for name in ("inputs.json","common_state.pkl"):
        target=folder/name
        try: target.symlink_to(HERE/name)
        except FileExistsError:
            assert target.resolve()==(HERE/name).resolve()
    (folder/"replay/fixtures").mkdir(parents=True,exist_ok=True)
    with patch.object(common,"HERE",folder),patch.object(common,"STEPS",(float("inf"),)), \
         patch.object(persistent,"Motion",Motion):
        common.replay(step)
    path=folder/"replay/branches"/f"{step:g}.json"
    x=json.loads(path.read_text())
    x.update(report_cutoff=cutoff,law="continuous_patch_ports_v3_shared_pressure",guard_trace=ACTIVE.guard_rates,
             gross_exchange_pl=ACTIVE.film_water*donor.WATER_PL,maximum_port_error=ACTIVE.maximum_port_error)
    common.write(path,x)


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("action",choices=("run","extend","reporting"))
    parser.add_argument("--workers",type=int,default=2)
    args=parser.parse_args()
    initialize()
    jobs=[(s,.001) for s in (EXTRA if args.action=="extend" else STEPS)]
    if args.action=="reporting": jobs=[(.000625,.0005),(.000625,.002)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(task,jobs))
