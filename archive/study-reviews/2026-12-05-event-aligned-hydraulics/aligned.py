"""Rollback event brackets and conservative zero-time film-capture closure."""
from copy import deepcopy
from collections import Counter
import inspect
from math import expm1
from pathlib import Path
import pickle
import time
from unittest.mock import patch

import numpy as np
from scipy.spatial.distance import cdist

D=None
NET_STATIC={"g","geo","neck","normals","offsets","intervals","a","b","keys","coords","mode",
    "projected_sq","weights","zone_norm","support","adapted","shape","storage","instances","motion",
    "length","width","safe","max_gap","cross_area","capacity","inverse_mobility","stiffness","load",
    "key_index","pocket_index"}
LOG_FIELDS={"event_trace","rate_trace","graph_keys","trace_signature","is_trial",
            "align_brackets","align_zero","align_zero_rows","align_steps","align_rollback","failure_checkpoint"}


class ClosureFailure(RuntimeError): pass


def save(m,net):
    return ({k:deepcopy(v) for k,v in vars(m).items() if k not in D.common.EXCLUDE|LOG_FIELDS},
            {k:deepcopy(v) for k,v in vars(net).items() if k not in NET_STATIC})


def restore(m,net,state):
    # Restore copies because the next candidate mutates arrays in place.
    vars(m).update(deepcopy(state[0]))
    vars(net).update(deepcopy(state[1]))


def data(m,net,fluid,age,rho):
    recovered=net.recover(fluid[:,0],age)
    pressure=m.trial.radius_for_driver(m.model,net.g,fluid[:,0],recovered[0],rho)
    return recovered,pressure


def arguments(m,net,fluid,stress,rec,pressure,supply,load,seal,h):
    free,store,clear,width,area,mobility,rim,error=rec
    return m.model,net.g,fluid,free,pressure,mobility,clear,dict(supply=supply,load=load),stress,seal,h


def state(m,net,rec,donors):
    free,_,clear,width,area,_,rim,_=rec
    return D.signature(net,free,clear,width,area,rim,donors)


def zero_closure(m,net,fluid,stress,age,rho,supply,load,seal):
    charged0=m.charged
    injected0=m.injected.copy()
    native0=m.native_budget.copy()
    worst=0.
    for iteration in range(128):
        rec,p=data(m,net,fluid,age,rho)
        previous=fluid.copy(),net.bank.copy(),deepcopy(m.plan),net.engaged.copy()
        m.is_trial=True
        delta,bath,_,_=m.rates(*arguments(m,net,fluid,stress,rec,p,supply,load,seal,0.))
        fluid=fluid+delta
        net.advance(rec[0],p,rec[4],0.)
        error=float(abs(delta.sum(axis=0)).max(initial=0.))
        worst=max(worst,error)
        assert error<1e-12 and np.array_equal(m.injected,injected0) and np.array_equal(m.native_budget,native0)
        residual=max(float(abs(fluid-previous[0]).max(initial=0.)),
                     float(abs(net.bank-previous[1]).max(initial=0.)))
        if residual<=1e-12 and m.plan==previous[2] and np.array_equal(net.engaged,previous[3]):
            rec,p=data(m,net,fluid,age,rho)
            if iteration or m.charged!=charged0:
                m.align_zero.append(dict(t=age,iterations=iteration+1,residual=residual,
                    charge=float(m.charged-charged0),budget_error=worst,external_added=0.))
            row=m.record.individual(net.g,age,fluid[:,0],rec[0],rec[2],rec[0]>=m.geo.WET)
            m.align_zero_rows.append(row)
            return fluid,rec,p
    raise ClosureFailure(dict(t=age,kind="zero_time_capture_did_not_settle",iterations=128,
                              residual=residual,water=fluid[:,0].sum(),budget_error=worst))


def trial(m,net,fluid,stress,rec,p,age,rho,supply,load,seal,h):
    initial=state(m,net,rec,np.empty(0,dtype=int))
    delta,_,_,_=m.rates(*arguments(m,net,fluid,stress,rec,p,supply,load,seal,h))
    initial["donors"]=np.flatnonzero(m.pending_feed[:,0]>0.).tolist()
    net.advance(rec[0],p,rec[4],h)
    next_fluid=fluid+delta
    if next_fluid[:,0].min()<-1e-12 or next_fluid[:,1].min()<=-m.model.FILM:
        return True,initial,dict(invalid=True)
    next_fluid[:,0]=np.maximum(next_fluid[:,0],0.)
    next_stress=stress-expm1(-h/.8)*(1.-supply-stress)
    end,ep=data(m,net,next_fluid,age+h,rho)
    final=state(m,net,end,np.empty(0,dtype=int))
    m.rates(*arguments(m,net,next_fluid,next_stress,end,ep,supply,load,seal,h))
    final["donors"]=np.flatnonzero(m.pending_feed[:,0]>0.).tolist()
    return initial!=final,initial,final


def make_motion():
    class AlignedMotion(D.TracedMotion):
        def __init__(self,*args):
            super().__init__(*args)
            self.align_brackets=[]
            self.align_zero=[]
            self.align_zero_rows=[]
            self.align_steps=0
            self.align_rollback=[]

        def hydraulics(self,g,fluid,stress,supply,load,rho,seal,dt,small,arm):
            caller=inspect.currentframe().f_back.f_locals
            age=float(caller["t"])
            end=age+dt
            net=self.graph(g,caller["normals"],caller["offsets"])
            budget=np.zeros(2)
            maximum_crossing=0
            limiter=1.
            while age<end-1e-12:
                rec,p=data(self,net,fluid,age,rho)
                # Score both sides of every conservative instantaneous jump.
                self.align_zero_rows.append(self.record.individual(g,age,fluid[:,0],rec[0],rec[2],rec[0]>=self.geo.WET))
                fluid,rec,p=zero_closure(self,net,fluid,stress,age,rho,supply,load,seal)
                snapshot=save(self,net)
                h=min(self.small,end-age)
                self.is_trial=True
                candidates=0
                while True:
                    restore(self,net,snapshot)
                    changed,start_state,end_state=trial(self,net,fluid,stress,rec,p,age,rho,supply,load,seal,h)
                    candidates+=1
                    if not changed or h<=self.event_tolerance:
                        break
                    h*=.5
                restore(self,net,snapshot)
                self.is_trial=False
                if changed:
                    self.align_brackets.append(dict(lower=age,upper=age+h,width=h,
                                                    start=start_state,end=end_state,candidates=candidates))
                    recent=self.align_brackets[-64:]
                    if len(recent)==64 and recent[-1]["upper"]-recent[0]["lower"]<=.001:
                        changes=Counter((kind,index) for e in recent
                            for kind in ("wet","native","film","donors")
                            for index in set(e["start"].get(kind,()))^set(e["end"].get(kind,())))
                        guard,count=changes.most_common(1)[0]
                        if count>=32:
                            index=guard[1]
                            name=net.keys[index] if guard[0] in ("native","film") else net.g.pairs[index]
                            self.failure_checkpoint=dict(t=age,g=D.common.graph_pack(g),
                                fluid=fluid.copy(),stress=stress.copy(),rho=rho.copy(),
                                supply=supply.copy(),load=load.copy(),seal=seal,
                                motion=D.common.motion_pack(self),net=save(self,net)[1],
                                normals=net.normals.copy(),offsets=net.offsets.copy()*self.geo.R0,
                                guard=guard,name=name,free=float(rec[0][index]))
                            raise ClosureFailure(dict(t=age,kind="localized_event_chattering",guard=guard,
                                name=name,changes=count,cluster_span=recent[-1]["upper"]-recent[0]["lower"],
                                cluster=recent,accepted_steps=self.align_steps,
                                free=float(rec[0][index]),wet_threshold=float(self.geo.WET)))
                # Execute the accepted step once, in the original operation order.
                delta,b,q,limit=self.rates(*arguments(self,net,fluid,stress,rec,p,supply,load,seal,h))
                wet=rec[0]>=self.geo.WET
                opened=(rec[3]>=D.donor.base.WIDTH)&(rec[4]>=D.donor.base.AREA)&(rec[6]>=D.donor.base.MARGIN)&wet[g.edge].all(axis=1)
                self.record.record(age,h,net,fluid[:,0],rec[0],rec[1],rec[3],opened,q,rec[6],rec[2])
                net.advance(rec[0],p,rec[4],h)
                fluid=fluid+delta
                assert fluid[:,0].min()>=-1e-12 and fluid[:,1].min()>-self.model.FILM
                fluid[:,0]=np.maximum(fluid[:,0],0.)
                stress-=expm1(-h/.8)*(1.-supply-stress)
                budget+=b
                limiter=min(limiter,limit)
                maximum_crossing=max(maximum_crossing,int((wet&(rec[2]<=0.)).sum()))
                self.record.balance=max(self.record.balance,float(rec[-1]))
                self.align_steps+=1
                if self.align_steps%1000==0:
                    print("aligned progress",self.small,self.event_tolerance,age+h,self.align_steps,
                          len(self.align_brackets),flush=True)
                if self.align_steps>200000:
                    raise ClosureFailure(dict(t=age,kind="accepted_step_budget",steps=self.align_steps))
                age=min(end,age+h)
            free,*_,error=net.recover(fluid[:,0],end)
            self.record.balance=max(self.record.balance,float(error))
            self.cached_free=free
            self.modes,self.blocked=net.export()
            self.record.failures.extend(net.failures)
            return fluid,stress,budget,limiter,maximum_crossing
    return AlignedMotion


def execute(driver,job):
    global D
    D=driver
    step,tolerance=job
    D.initialize()
    with (D.HERE/"common_state.pkl").open("rb") as file:
        bundle=pickle.load(file)
    initial=bundle["checkpoint"]
    refs=D.donor.base.load()
    _,local,model,geo,_=refs
    local.screen.params(model,geo,35.,.8)
    motion=make_motion()(.5,1.,refs,True)
    vars(motion).update(initial["motion"]["state"])
    vars(motion.record).update(initial["motion"]["record"])
    vars(motion.registry).update(initial["motion"]["registry"])
    motion.small=step
    motion.event_tolerance=tolerance
    D.persistent.current=motion
    D.persistent.moving_geo=geo
    fluid,stress=initial["fluid"].copy(),initial["stress"].copy()
    g=geo.Contacts(**deepcopy(initial["g"]))
    allocator=D.persistent.Remap(model.remap,geo,lambda:True,D.donor.base.MARGIN,lambda:motion.net.age)
    start_source=motion.native_budget.copy()+motion.injected.copy()
    initial_amounts=fluid.sum(axis=0)
    loss=np.zeros(2)
    boundaries=[]
    wet,links=set(),set()
    crossed=0
    begin=time.monotonic()
    failure=None
    with patch.object(D.donor.base,"rates",motion.rates), \
         patch.object(D.donor.prior,"physical_exchange",motion.audited_exchange), \
         patch.object(D.donor.engine.Network,"recover",D.recover_trace), \
         patch.object(D.persistent.moving.solver,"HERE",D.HERE/"replay"), \
         patch.object(D.persistent.moving,"HERE",D.HERE/"replay"), \
         patch.object(D.persistent.moving.solver.base.EdgeNetwork,"solve_group",D.persistent.moving.volume_constraint):
        try:
            for frame in bundle["frames"]:
                fluid,stress,_,_,c=D.common.hydraulic_call(motion,g,fluid,stress,frame)
                crossed=max(crossed,c)
                motion.registry.advect(frame["transform"])
                motion.bounds=frame["next_normals"],frame["next_offsets"]
                dest=geo.Contacts(**deepcopy(frame["destination"]))
                fluid,missing=allocator(g,dest,fluid)
                loss+=missing
                stress=stress[cdist(dest.xyz,g.xyz).argmin(axis=1)]
                g=dest
                report,wet,links=D.common.readout_call(motion,g,fluid,frame,wet,links)
                crossed=max(crossed,report["crossing"])
                net=motion.net
                row=motion.record.individual(g,frame["t"]+.5,fluid[:,0],net.last_free,net.last_clear,net.last_free>=geo.WET)
                boundaries.append(row)
                print("aligned",step,tolerance,row["t"],row["share"],motion.align_steps,round(time.monotonic()-begin,1),flush=True)
        except ClosureFailure as error:
            failure=error.args[0]
            if hasattr(motion,"failure_checkpoint"):
                checkpoint=motion.failure_checkpoint
                fluid=checkpoint["fluid"]
                g=motion.net.g
                folder=D.HERE/"failure-checkpoints"
                folder.mkdir(exist_ok=True)
                with (folder/f"{step:g}-{tolerance:g}.pkl").open("wb") as file:
                    pickle.dump(checkpoint,file,protocol=5)
    rows=[r for r in motion.record.individual_tail if r["t"]>=43.]+boundaries+motion.align_zero_rows
    target=rows[0]["label"] if rows else None
    complete=failure is None and boundaries[-1]["t"]==48.
    budget_error=(fluid.sum(axis=0)+loss-initial_amounts-
                  (motion.native_budget+motion.injected-start_source)) if complete or hasattr(motion,"failure_checkpoint") else None
    if budget_error is not None:
        np.testing.assert_allclose(budget_error,0.,rtol=0.,atol=1e-10)
        assert abs(motion.charged-motion.released-motion.net.inventory)<1e-10
    gate=complete and not crossed and not motion.record.failures and all(
        r["share"]>=.8 and r["label"]==target and r["clearance"]>=D.donor.base.MARGIN for r in rows)
    result=dict(maximum_step=step,event_tolerance=tolerance,complete=complete,failure=failure,
        qualified=bool(gate),minimum_share=min(r["share"] for r in rows),
        final=boundaries[-1] if boundaries else None,boundaries=boundaries,
        micro=[r for r in motion.record.individual_tail if r["t"]>=43.],
        zero_rows=motion.align_zero_rows,brackets=motion.align_brackets,zero_events=motion.align_zero,
        accepted_steps=motion.align_steps,fluid=fluid.tolist(),pairs=g.pairs,
        budget_error=None if budget_error is None else budget_error.tolist(),
        film_ledger_error=motion.charged-motion.released-motion.net.inventory,
        inventory_error=motion.record.balance,source_delta=(motion.native_budget+motion.injected-start_source).tolist(),
        exterior_crossings=crossed,native_rejections=len(motion.record.failures),
        checkpoint_sha256=D.common.digest(D.HERE/"common_state.pkl"),elapsed=time.monotonic()-begin)
    D.common.write(D.HERE/"aligned"/f"{step:g}-{tolerance:g}.json",result)
    print("aligned completed",step,tolerance,complete,gate,result["minimum_share"],
          None if failure is None else {k:v for k,v in failure.items() if k!="cluster"},flush=True)
    return result
