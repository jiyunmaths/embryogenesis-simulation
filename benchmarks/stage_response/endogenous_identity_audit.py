"""Independent saved-data audit of endogenous fresh-cohort identity maintenance.

Rebuilds rational intracellular rates and conservative transport without importing
this study's producer RHS, graph builder or observation classifiers. Old sources
and their qualifications remain immutable; this file adds no trajectory solves.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from benchmarks.stage_response.fresh_identity_audit import (
    bands,birth_map as original_birth_map,bounds,clean,compare,digest,
    eigen_error,fd_jacobian,ligand_source,regulator_fluxes,sha,
)


def geometry(capacities,ancestor,diffusivity,rewired=False,family_order=None):
    """Unit-area cyclic material intervals; ordering changes adjacency only."""
    V=np.asarray(capacities);ancestor=np.asarray(ancestor);n=len(V)
    if rewired:
        if family_order is None:raise ValueError('A fixed family permutation is required')
        order=np.concatenate([np.flatnonzero(ancestor==a) for a in family_order])
    else:order=np.arange(n)
    if len(order)!=n or not np.array_equal(np.sort(order),np.arange(n)):
        raise ValueError('Every compartment must occur exactly once in ring ordering')
    nxt=np.roll(order,-1);distance=(V[order]+V[nxt])/2;g=diffusivity/distance
    K=np.zeros((n,n));np.add.at(K,(order,order),g);np.add.at(K,(nxt,nxt),g)
    np.add.at(K,(order,nxt),-g);np.add.at(K,(nxt,order),-g)
    return dict(order=order,face_distances=distance,edge_conductances=g,K=K,laplacian=-K/V[:,None])


def rates(cfg,y,signal_context,capacities,K):
    """16n layout: original15n followed by signed net exchange amount T_n."""
    y=np.asarray(y);V=np.asarray(capacities);n=len(V);shape=y.shape[:-1]
    x=y[...,:4*n].reshape(shape+(n,4));F=y[...,4*n:5*n]
    signal=cfg['common_signal'] if signal_context=='common' else F
    production,loss=regulator_fluxes(cfg,x,signal);q=ligand_source(cfg,x[...,1]);decay=cfg['ligand_parameters']['kdf']*F
    if signal_context=='common':exchange=np.zeros_like(F)
    elif signal_context=='shared':
        weighted=(q*V).sum(-1,keepdims=True)/V.sum();exchange=V*(weighted-q)
    else:exchange=-F@np.asarray(K).T
    return np.concatenate([(production-loss).reshape(shape+(4*n,)),q-decay+exchange/V,
        x[...,:2].reshape(shape+(2*n,)),(production[...,:3]*V[:,None]).reshape(shape+(3*n,)),
        (loss[...,:3]*V[:,None]).reshape(shape+(3*n,)),q*V,decay*V,exchange],axis=-1)


def birth_map(y,V,G0,F0,fractions,divide=True):
    y=np.asarray(y);n=len(V)
    first,W,Gnew,Fnew=original_birth_map(y[:15*n],V,G0,F0,fractions,divide)
    T=np.repeat(y[15*n:16*n],2)*np.tile(fractions,n) if divide else y[15*n:16*n].copy()
    return np.r_[first,T],W,Gnew,Fnew


def balances(y,V,G0,F0):
    y=np.asarray(y);V=np.asarray(V);n=len(V);shape=y.shape[:-1]
    x=y[...,:4*n].reshape(shape+(n,4));F=y[...,4*n:5*n]
    P=y[...,7*n:10*n].reshape(shape+(n,3));D=y[...,10*n:13*n].reshape(shape+(n,3))
    PF,DF,T=y[...,13*n:14*n],y[...,14*n:15*n],y[...,15*n:16*n]
    g=V[:,None]*x[...,:3]-G0-P+D;f=V*F-F0-PF+DF-T
    gs=np.maximum.reduce([np.broadcast_to(G0,P.shape),abs(P),abs(D),np.full(P.shape,1e-300)])
    fs=np.maximum.reduce([np.broadcast_to(F0,PF.shape),abs(PF),abs(DF),abs(T),np.full(PF.shape,1e-300)])
    return g,f,g/gs,f/fs

META=['capacities','ancestor','path','parent_index','generation','GNR_origin','F_origin']


def tasks(cfg):
    main=[dict(source_clock=ci,pi=pi,context=context,count=count,solver=solver,naive=False,
        key=f'c{ci}-{pi:02d}-{context}-{count}-{solver}') for ci in range(2) for pi in range(cfg['populations'])
        for context in cfg['contexts'] for count in cfg['counts'] for solver in cfg['solvers']]
    canonical=[dict(source_clock=0,pi=0,context=context,count=count,solver=solver,naive=True,
        key=f'naive-{context}-{count}-{solver}') for context in cfg['contexts'] for count in cfg['counts'] for solver in cfg['solvers']]
    return main+canonical


def initial_state(cfg,initial,task):
    n=cfg['cells'];V=np.ones(n)
    if task['naive']:x=np.broadcast_to(np.asarray(cfg['initial_cell']),(n,4)).copy();F=np.full(n,cfg['common_signal'])
    else:x=np.asarray(initial['x'][task['source_clock'],task['pi']]).copy();F=np.asarray(initial['F'][task['source_clock'],task['pi']]).copy()
    y=np.r_[x.ravel(),F,np.zeros(11*n)]
    return y,dict(capacities=V,ancestor=np.arange(n),path=np.full(n,'',dtype='U2'),parent_index=np.full(n,-1,int),generation=np.zeros(n,int),GNR_origin=V[:,None]*x[:,:3],F_origin=V*F)


def lineage_birth(cfg,y,meta,divide):
    z,V,G0,F0=birth_map(y,meta['capacities'],meta['GNR_origin'],meta['F_origin'],cfg['division_fractions'],divide)
    if not divide:return z,{key:np.asarray(value).copy() for key,value in meta.items()}
    n=len(meta['capacities'])
    return z,dict(capacities=V,ancestor=np.repeat(meta['ancestor'],2),path=np.asarray([str(p)+str(k) for p in meta['path'] for k in range(2)],dtype='U2'),
        parent_index=np.repeat(np.arange(n),2),generation=np.repeat(meta['generation'],2)+1,GNR_origin=G0,F_origin=F0)


def declared_geometry(cfg,meta,context,phase_start):
    V=meta['capacities'];n=len(V);reordered=context=='rewired' and cfg['rewire_start']<=phase_start<cfg['rewire_end']
    result=geometry(V,meta['ancestor'],cfg['diffusivity'],reordered,cfg['permutation'])
    result['widths']=V[result['order']];result['centers']=np.cumsum(result['widths'])-result['widths']/2
    result['length']=float(V.sum());result['area']=1.
    if context in ['common','shared']:
        result['K']=np.zeros((n,n));result['laplacian']=np.zeros((n,n));result['edge_conductances']=np.zeros(n)
    symmetric=result['K']/np.sqrt(V[:,None]*V[None,:])
    result['transport_eigenvalues']=-np.linalg.eigvalsh(symmetric)[::-1]
    result['kind']='isolated' if context=='common' else 'shared_pool' if context=='shared' else 'ring'
    return result


def invariant_upper(cfg,y,V):
    n=len(V);x=y[:4*n].reshape(n,4);upper=np.maximum(x,bounds(cfg['parameters']));upper[:,3]=1.
    Fmax=max(float(y[4*n:5*n].max()),float(ligand_source(cfg,upper[:,1]).max()/cfg['ligand_parameters']['kdf']))
    return np.r_[upper.ravel(),np.full(n,Fmax)]


def collect(cfg,initial,root,check):
    root=Path(root);lim=cfg['limits'];B=bounds(cfg['parameters'])
    parent_cfg=json.loads((Path(cfg['source']['root'])/'registration.json').read_text())
    parent_ends=parent_cfg['garden']['segments'][1:]
    maxima={k:0. for k in ['source','rhs','window','event','event_conservation','physical_box','gene_budget','ligand_budget',
        'global_ligand','exchange_sum','transport_sum','shared_spread','geometry','spectrum','jacobian','count_prefix','rewire_prefix','solver_path','solver_window','reference_replay']}
    out={};prefixes={};rewireprefix={};paired={}
    for task in tasks(cfg):
        key=task['key'];label='case/'+key+'/';y,meta=initial_state(cfg,initial,task);phase_data=[]
        if task['naive']:oldP=oldD=0.;Q0=float(meta['F_origin'].sum())
        else:
            ci,pi=task['source_clock'],task['pi'];oldP=initial['production'][ci,pi];oldD=initial['degradation'][ci,pi];Q0=initial['initial_total'][pi]
        with np.load(root/'cases'/(key+'.npz'),allow_pickle=False) as data:
            for name,expected in [('source_GNRE',y[:4*cfg['cells']].reshape(cfg['cells'],4)),('source_F',y[4*cfg['cells']:5*cfg['cells']]),('source_capacities',meta['capacities']),('readout_times',np.asarray(cfg['readout_times']))]:
                check(label+name,not np.array_equal(data[name],expected))
            for phase,(start,end) in enumerate(zip(cfg['segments'][:-1],cfg['segments'][1:])):
                if phase:
                    birth=task['count']=='divided' and start in cfg['division_times'];z,postmeta=lineage_birth(cfg,y,meta,birth);bp=f'boundary{phase-1}_'
                    kind='division' if birth else 'rewire_start' if task['context']=='rewired' and start==cfg['rewire_start'] else 'rewire_end' if task['context']=='rewired' and start==cfg['rewire_end'] else 'identity'
                    check(label+bp+'time',abs(float(data[bp+'time'])-start));check(label+bp+'kind',str(data[bp+'kind'])!=kind)
                    for name,expected in [('state_before',y),('state_after',z)]:
                        err=float(not np.array_equal(data[bp+name],expected));check(label+bp+name,err);maxima['event']=max(maxima['event'],err)
                    for which,values in [('before',meta),('after',postmeta)]:
                        for field,value in values.items():check(label+bp+field+'_'+which,not np.array_equal(data[bp+field+'_'+which],value))
                    if birth:
                        n=len(meta['capacities']);m=2*n;v=meta['capacities'];w=postmeta['capacities'].reshape(n,2)
                        ga=(z[:4*m].reshape(n,2,4)[:,:,:3]*w[:,:,None]).sum(1)-v[:,None]*y[:4*n].reshape(n,4)[:,:3]
                        fa=(z[4*m:5*m].reshape(n,2)*w).sum(1)-v*y[4*n:5*n]
                        err=max(float(abs(ga).max()),float(abs(fa).max()),abs(float(w.sum()-v.sum())))
                        check(label+bp+'amount',err,lim['event_conservation']);maxima['event_conservation']=max(maxima['event_conservation'],err)
                    for which,state,metadata,gstart in [('before',y,meta,cfg['segments'][phase-1]),('after',z,postmeta,start)]:
                        n=len(metadata['capacities']);geo=declared_geometry(cfg,metadata,task['context'],gstart)
                        signal=np.full(n,cfg['common_signal']) if task['context']=='common' else state[4*n:5*n]
                        dy=rates(cfg,state,task['context'],metadata['capacities'],geo['K']);flow=dy[15*n:16*n]/metadata['capacities']
                        check(label+bp+'signal_'+which,float(abs(data[bp+'signal_'+which]-signal).max()),lim['independent_rhs'])
                        check(label+bp+'flow_'+which,float(abs(data[bp+'flow_'+which]-flow).max()),lim['independent_rhs'])
                    y,meta=z,postmeta
                pre=f'phase{phase}_';V=meta['capacities'];n=len(V);geo=declared_geometry(cfg,meta,task['context'],start)
                values=data[pre+'state'];times=data[pre+'times'];inside=data[pre+'internal_state'];it=data[pre+'internal_times']
                expected_times=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
                check(label+pre+'times',not np.array_equal(times,expected_times));check(label+pre+'shape',values.shape!=(len(times),16*n) or inside.shape!=(len(it),16*n))
                check(label+pre+'adaptive_clock',not(np.isfinite(it).all() and it[0]==start and it[-1]==end and(np.diff(it)>0).all()))
                for field in META:check(label+pre+field,not np.array_equal(data[pre+field],meta[field]))
                for field in ['state','internal_state','rhs','signal','flow','transport_rate','physical_upper']:check(label+pre+'finite/'+field,not np.isfinite(data[pre+field]).all())
                for field,value in [('initial',data[pre+'initial']),('sampled',values[0]),('accepted',inside[0])]:
                    err=float(not np.array_equal(value,y));check(label+pre+field,err);maxima['source']=max(maxima['source'],err)
                check(label+pre+'endpoint',not np.array_equal(values[-1],inside[-1]))
                for field,expected in geo.items():
                    actual=data[pre+'geometry_'+field]
                    if field=='kind':check(label+pre+'geometry_'+field,str(actual)!=expected);continue
                    err=float(abs(actual-expected).max(initial=0.));check(label+pre+'geometry_'+field,err,lim['transport_spectrum']);maxima['geometry']=max(maxima['geometry'],err)
                err=max(float(abs(geo['laplacian'].sum(1)).max()),float(abs(V@geo['laplacian']).max()),float(abs(geo['K']-geo['K'].T).max()))
                check(label+pre+'transport_operator',err,lim['transport_conservation']);maxima['spectrum']=max(maxima['spectrum'],float(abs(np.asarray(data[pre+'geometry_transport_eigenvalues'])-geo['transport_eigenvalues']).max()))
                derivative=rates(cfg,values,task['context'],V,geo['K']);err=float(abs(derivative-data[pre+'rhs']).max());check(label+pre+'rhs',err,lim['independent_rhs']);maxima['rhs']=max(maxima['rhs'],err)
                actual_signal=np.full((len(times),n),cfg['common_signal']) if task['context']=='common' else values[:,4*n:5*n]
                check(label+pre+'signal',float(abs(data[pre+'signal']-actual_signal).max()),lim['independent_rhs'])
                for field,expected in [('transport_rate',derivative[:,15*n:16*n]),('flow',derivative[:,15*n:16*n]/V)]:check(label+pre+field,float(abs(data[pre+field]-expected).max()),lim['independent_rhs'])
                transport_error=float(abs(derivative[:,15*n:16*n].sum(-1)).max());check(label+pre+'transport_sum',transport_error,lim['transport_conservation']);maxima['transport_sum']=max(maxima['transport_sum'],transport_error)
                upper=invariant_upper(cfg,y,V);check(label+pre+'upper',float(abs(data[pre+'physical_upper']-upper).max()),1e-12)
                for description,states in [('sampled',values),('accepted',inside)]:
                    norm=states[:,:5*n]/upper;violation=max(0.,float(-norm.min()),float((norm-1).max()));check(label+pre+description+'/physical',violation,lim['physical_box']);maxima['physical_box']=max(maxima['physical_box'],violation)
                    _,_,g,f=balances(states,V,meta['GNR_origin'],meta['F_origin']);ge,fe=float(abs(g).max()),float(abs(f).max())
                    check(label+pre+description+'/gene',ge,lim['relative_gene_budget']);check(label+pre+description+'/ligand',fe,lim['relative_ligand_budget']);maxima['gene_budget']=max(maxima['gene_budget'],ge);maxima['ligand_budget']=max(maxima['ligand_budget'],fe)
                    T=states[:,15*n:16*n];ts=float(abs(T.sum(-1)).max());check(label+pre+description+'/exchange_sum',ts,lim['transport_conservation']);maxima['exchange_sum']=max(maxima['exchange_sum'],ts)
                    current=states[:,4*n:5*n]@V;P=states[:,13*n:14*n].sum(-1);D=states[:,14*n:15*n].sum(-1)
                    err=float((abs(current-Q0-oldP+oldD-P+D)/np.maximum.reduce([np.full(len(states),Q0),abs(oldP+P),abs(oldD+D)])).max())
                    check(label+pre+description+'/formation_plus_ligand',err,lim['relative_ligand_budget']);maxima['global_ligand']=max(maxima['global_ligand'],err)
                    counters=states[:,5*n:15*n]
                    check(label+pre+description+'/counter_positive',max(0.,float(-counters.min())),lim['physical_box']);check(label+pre+description+'/counter_monotone',max(0.,float(-np.diff(counters,axis=0).min())),lim['physical_box'])
                    if task['context']=='shared':
                        err=float(np.ptp(states[:,4*n:5*n],axis=-1).max());check(label+pre+description+'/shared_uniform',err,lim['shared_spread']);maxima['shared_spread']=max(maxima['shared_spread'],err)
                expected_probe=task['source_clock']==0 and task['pi']==0
                check(label+pre+'jacobian_probe_present',bool(data[pre+'jacobian_probe_present'])!=expected_probe)
                if expected_probe:
                    physical=values[0,:5*n];scale=np.r_[np.tile(B,n),np.full(n,cfg['common_signal'])]
                    f=lambda z:rates(cfg,np.r_[z,np.zeros(11*n)],task['context'],V,geo['K'])[:5*n]
                    J=fd_jacobian(f,physical,scale);saved=data[pre+'physical_jacobian'];err=float(abs((J-saved)*scale[None,:]/scale[:,None]).max())
                    check(label+pre+'independent_jacobian',err,lim['independent_jacobian']);maxima['jacobian']=max(maxima['jacobian'],err)
                phase_data.append(dict(state=values.copy(),times=times.copy(),internal_times=it.copy(),internal_state=inside.copy(),meta={k:np.asarray(v).copy() for k,v in meta.items()}));y=values[-1].copy()
            windows=[]
            for wi,t in enumerate(cfg['readout_times']):
                phase=int(np.searchsorted(cfg['segments'][1:],t,side='left'));part=phase_data[phase];n=len(part['meta']['capacities']);hi=round((t-part['times'][0])/cfg['sample_interval']);lo=round((t-cfg['readout_window']-part['times'][0])/cfg['sample_interval'])
                states=part['state'];GN=((states[hi,5*n:7*n]-states[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2);wp=f'w{wi}_'
                check(label+wp+'time',abs(float(data[wp+'time'])-t));check(label+wp+'phase',int(data[wp+'phase_index'])!=phase)
                err=float(abs(data[wp+'GN']-GN).max());check(label+wp+'window',err,lim['independent_window']);maxima['window']=max(maxima['window'],err)
                for field,expected in [('state',states[hi]),('GNRE',states[hi,:4*n].reshape(n,4)),('F',states[hi,4*n:5*n]),('signal',np.full(n,cfg['common_signal']) if task['context']=='common' else states[hi,4*n:5*n])]:check(label+wp+field,not np.array_equal(data[wp+field],expected))
                for field in META:check(label+wp+field,not np.array_equal(data[wp+field],part['meta'][field]))
                windows.append(dict(GN=GN,GNRE=states[hi,:4*n].reshape(n,4),F=states[hi,4*n:5*n],signal=np.full(n,cfg['common_signal']) if task['context']=='common' else states[hi,4*n:5*n],state=states[hi].copy(),**part['meta']))
            out[key]=dict(task=task,windows=windows,last_entry_state=phase_data[-1]['state'][0].copy(),last_capacities=phase_data[-1]['meta']['capacities'].copy())
            pk=(task['naive'],task['source_clock'],task['pi'],task['context'],task['solver'])
            sig=digest(*[phase_data[0][field] for field in ['times','state','internal_times','internal_state']])
            if task['count']=='undivided':prefixes[pk]=sig
            else:
                err=float(prefixes[pk]!=sig);check(label+'count_prefix',err);maxima['count_prefix']=max(maxima['count_prefix'],err)
            pk=(task['naive'],task['source_clock'],task['pi'],task['count'],task['solver'])
            sig=digest(*[part[field] for part in phase_data[:2] for field in ['times','state','internal_times','internal_state']])
            if task['context']=='local':rewireprefix[pk]=sig
            elif task['context']=='rewired':
                err=float(rewireprefix[pk]!=sig);check(label+'rewire_prefix',err);maxima['rewire_prefix']=max(maxima['rewire_prefix'],err)
            pk=(task['naive'],task['source_clock'],task['pi'],task['context'],task['count'])
            if task['solver']=='BDF':paired[pk]=[p['state'][:,:5*len(p['meta']['capacities'])].copy() for p in phase_data]
            else:
                old=paired.pop(pk)
                for phase,(previous,part) in enumerate(zip(old,phase_data)):
                    n=len(part['meta']['capacities']);scale=np.r_[np.tile(B,n),np.full(n,cfg['common_signal'])];err=float(abs((part['state'][:,:5*n]-previous)/scale).max());check(label+f'solver_path/{phase}',err,lim['solver_path']);maxima['solver_path']=max(maxima['solver_path'],err)
                peer=out[key.removesuffix('-Radau')+'-BDF']['windows']
                for wi,(current,previous) in enumerate(zip(windows,peer)):
                    err=float(abs((current['GN']-previous['GN'])/B[:2]).max());check(label+f'solver_window/{wi}',err,lim['solver_window']);maxima['solver_window']=max(maxima['solver_window'],err)
            if not task['naive'] and task['context']=='common':
                parent=Path(cfg['source']['root'])/'cases'/f'c{task["source_clock"]}-{task["pi"]:02d}-common-{task["count"]}-{task["solver"]}.npz'
                with np.load(parent,allow_pickle=False) as reference:
                    for part in phase_data:
                        # Parent common-input physical ODE is unchanged. New
                        # phase boundaries add numerical stops, not new cues.
                        start=float(part['times'][0]);end=float(part['times'][-1]);n=len(part['meta']['capacities']);scale=np.r_[np.tile(B,n),np.full(n,cfg['common_signal'])]
                        for ti,t in enumerate(part['times']):
                            old_phase=int(np.searchsorted(parent_ends,t,side='left'))
                            if t==start and t in cfg['division_times']:old_phase+=1
                            pt=reference[f'phase{old_phase}_times'];take=np.flatnonzero(pt==t)
                            check(label+'reference_time/'+str(t),len(take)!=1)
                            err=float(abs((part['state'][ti,:5*n]-reference[f'phase{old_phase}_state'][take[0],:5*n])/scale).max());maxima['reference_replay']=max(maxima['reference_replay'],err)
                        check(label+'reference_replay/'+str(start),maxima['reference_replay'],lim['reference_replay'])
                    for wi,t in enumerate(cfg['readout_times']):
                        oldwi=parent_cfg['garden']['readout_times'].index(t)
                        err=float(abs((windows[wi]['GN']-reference[f'w{oldwi}_GN'])/B[:2]).max())
                        check(label+'reference_window/'+str(t),err,lim['reference_replay']);maxima['reference_replay']=max(maxima['reference_replay'],err)
    return out,maxima

FLAGS=['band_retention','regenerated_retention','inheritance','local_reference_stable','return_to_local','effective_context_challenge']


def observe_family(cfg,source,case,undivided,local):
    source=np.asarray(source);B=bounds(cfg['parameters']);lim=cfg['limits'];m=len(source)
    eligible=np.isin(source,[0,1]);flags={k:np.zeros(m,bool) for k in FLAGS}
    w,ud,sham=case['windows'],undivided['windows'],local['windows'];codes=[bands(v['GN'],B) for v in w]
    production=[None]*m;postbirth=[None]*m;md=np.zeros(m);rd=np.zeros(m);cue=np.zeros(m);signal=np.zeros(m)
    n=len(w[3]['capacities']);P=w[3]['state'][7*n:10*n].reshape(n,3);origin=w[3]['GNR_origin']
    entry=case['last_entry_state'];xentry=entry[:4*n].reshape(n,4);Pentry=entry[7*n:10*n].reshape(n,3)
    delta=abs((w[1]['GN']-sham[1]['GN'])/B[:2]).max(-1);sd=abs(w[1]['signal']-sham[1]['signal'])/cfg['common_signal']
    for a in range(m):
        selections=[v['ancestor']==a for v in w];at_cue=selections[1];at_end=selections[3]
        cue[a]=delta[at_cue].min();signal[a]=sd[at_cue].min();mother_errors=[];local_errors=[]
        for wi in [2,3]:
            parent=ud[wi]['GN'][ud[wi]['ancestor']==a]
            if len(parent)!=1:raise ValueError('A unique matched undivided ancestor is required')
            if not np.array_equal(w[wi]['ancestor'],sham[wi]['ancestor']):raise ValueError('Graph rewiring may not reindex cells')
            error=(w[wi]['GN'][selections[wi]]-parent[0])/B[:2]
            mother_errors.extend(np.sqrt((error*error).mean(-1)))
            local_errors.extend(abs((w[wi]['GNRE'][selections[wi]]-sham[wi]['GNRE'][selections[wi]])/B).max(-1))
        md[a]=max(mother_errors);rd[a]=max(local_errors)
        if not eligible[a]:continue
        code=int(source[a]);marker=1-code
        production[a]=float((P[at_end,marker]/origin[at_end,marker]).min())
        actual_amount=case['last_capacities'][at_end]*xentry[at_end,marker]
        postbirth[a]=float(((P[at_end,marker]-Pentry[at_end,marker])/actual_amount).min())
        retained=all(np.all(codes[wi][selections[wi]]==code) for wi in [1,2,3])
        reference=all(np.all(bands(sham[wi]['GN'],B)[sham[wi]['ancestor']==a]==code) for wi in [1,2,3])
        parent_stable=all(np.all(bands(ud[wi]['GN'],B)[ud[wi]['ancestor']==a]==code) for wi in [1,2,3])
        regenerated=retained and production[a]>=lim['new_production_ratio']
        flags['band_retention'][a]=retained;flags['regenerated_retention'][a]=regenerated
        flags['inheritance'][a]=regenerated and parent_stable and md[a]<=lim['division_GN_distance']
        flags['local_reference_stable'][a]=reference
        flags['return_to_local'][a]=regenerated and reference and rd[a]<=lim['return_distance']
        flags['effective_context_challenge'][a]=cue[a]>=lim['response_floor']
    return dict(eligible=eligible,source_codes=source,**flags,min_marker_production_ratio=production,min_actual_last_window_production_ratio=postbirth,
        max_mother_GN_RMS=md,max_return_GNRE=rd,min_context_displacement=cue,min_normalized_signal_displacement=signal,
        bands_by_window=codes,all_cell_band_counts=[[(row==k).sum() for k in range(4)] for row in codes])


def observations(cfg,initial,collected):
    P=cfg['populations'];contexts=cfg['contexts'];solvers=list(cfg['solvers']);records={};rows=[]
    strong=np.zeros((2,len(solvers),len(contexts),P),bool);challenge=np.zeros((2,len(solvers),P),bool)
    for ci in range(2):
      for mi,solver in enumerate(solvers):
        for pi in range(P):
            source=np.asarray(initial['stable_codes'][ci,pi]);eligible=np.isin(source,[0,1])
            origin_ok=bool(initial['formation_opposing'][ci,pi] and (source==0).sum()>=2 and (source==1).sum()>=2)
            challenge_ok=origin_ok
            for xi,context in enumerate(contexts):
                success=origin_ok
                for count in cfg['counts']:
                    key=f'c{ci}-{pi:02d}-{context}-{count}-{solver}'
                    obs=observe_family(cfg,source,collected[key],collected[f'c{ci}-{pi:02d}-{context}-undivided-{solver}'],collected[f'c{ci}-{pi:02d}-local-{count}-{solver}'])
                    records[key]=dict(source_clock=ci,preparation=pi,solver=solver,context=context,count=count,**obs)
                    success=success and bool(obs['regenerated_retention'][eligible].all()) and bool(obs['inheritance'][eligible].all())
                    if context=='rewired':
                        for flag in ['regenerated_retention','inheritance','return_to_local','effective_context_challenge']:
                            challenge_ok=challenge_ok and bool(obs[flag][eligible].all())
                strong[ci,mi,xi,pi]=success
            challenge[ci,mi,pi]=challenge_ok and strong[ci,mi,contexts.index('local'),pi] and strong[ci,mi,contexts.index('rewired'),pi]
        for context in contexts:
          for count in cfg['counts']:
            group=[records[f'c{ci}-{pi:02d}-{context}-{count}-{solver}'] for pi in range(P)]
            row=dict(source_clock=ci,source_dt=float(initial['source_dt'][ci]),solver=solver,context=context,count=count,all_preparations=P,all_source_ancestors=P*cfg['cells'])
            for code,profile in [(0,'N'),(1,'G')]:
                row[profile+'_stable_source_origins']=sum(np.count_nonzero(v['source_codes']==code) for v in group)
                for flag in FLAGS:row[profile+'_'+flag+'_count']=sum(np.count_nonzero(v[flag][v['source_codes']==code]) for v in group)
            rows.append(row)
    robust=strong.all(0);robust_challenge=challenge.all(0)
    robust_rows=[dict(solver=solver,context=context,all_preparations=P,context_both_source_count=int(robust[mi,xi].sum()),context_both_source_ids=np.flatnonzero(robust[mi,xi]).tolist(),evidence_floor_met=bool(robust[mi,xi].sum()>=cfg['limits']['evidence_preparations']))
        for mi,solver in enumerate(solvers) for xi,context in enumerate(contexts)]
    challenge_rows=[dict(solver=solver,all_preparations=P,rewire_challenge_both_source_count=int(robust_challenge[mi].sum()),rewire_challenge_both_source_ids=np.flatnonzero(robust_challenge[mi]).tolist(),evidence_floor_met=bool(robust_challenge[mi].sum()>=cfg['limits']['evidence_preparations'])) for mi,solver in enumerate(solvers)]
    solver_mismatches=[];source_mismatches=[]
    for ci in range(2):
      for pi in range(P):
       for context in contexts:
        for count in cfg['counts']:
            pair=[records[f'c{ci}-{pi:02d}-{context}-{count}-{solver}'] for solver in solvers]
            for flag in FLAGS:
                bad=np.flatnonzero(pair[0][flag]!=pair[1][flag])
                if len(bad):solver_mismatches.append(dict(source_clock=ci,preparation=pi,context=context,count=count,flag=flag,ancestors=bad.tolist()))
            for wi in range(4):
                bad=np.flatnonzero(pair[0]['bands_by_window'][wi]!=pair[1]['bands_by_window'][wi])
                if len(bad):solver_mismatches.append(dict(source_clock=ci,preparation=pi,context=context,count=count,flag=f'all_cell_bands_{wi}',descendants=bad.tolist()))
    for solver in solvers:
      for pi in range(P):
       for context in contexts:
        for count in cfg['counts']:
            pair=[records[f'c{ci}-{pi:02d}-{context}-{count}-{solver}'] for ci in range(2)]
            for flag in ['source_codes',*FLAGS]:
                bad=np.flatnonzero(pair[0][flag]!=pair[1][flag])
                if len(bad):source_mismatches.append(dict(solver=solver,preparation=pi,context=context,count=count,flag=flag,ancestors=bad.tolist()))
            for wi in range(4):
                bad=np.flatnonzero(pair[0]['bands_by_window'][wi]!=pair[1]['bands_by_window'][wi])
                if len(bad):source_mismatches.append(dict(solver=solver,preparation=pi,context=context,count=count,flag=f'all_cell_bands_{wi}',descendants=bad.tolist()))
    strong_mismatches=[dict(solver=solvers[mi],context=contexts[xi],preparation=int(pi)) for mi,xi,pi in np.argwhere(strong[0]!=strong[1])]
    challenge_mismatches=[dict(solver=solvers[mi],preparation=int(pi)) for mi,pi in np.argwhere(challenge[0]!=challenge[1])]
    controls={};B=bounds(cfg['parameters'])
    for solver in solvers:
      for context in contexts:
       for count in cfg['counts']:
        key=f'naive-{context}-{count}-{solver}';codes=[bands(w['GN'],B) for w in collected[key]['windows']]
        controls[key]=dict(solver=solver,context=context,count=count,bands_by_window=codes,all_cell_band_counts=[[(row==k).sum() for k in range(4)] for row in codes])
    for context in contexts:
      for count in cfg['counts']:
        a,b=[controls[f'naive-{context}-{count}-{solver}'] for solver in solvers]
        for wi in range(4):
            bad=np.flatnonzero(a['bands_by_window'][wi]!=b['bands_by_window'][wi])
            if len(bad):solver_mismatches.append(dict(naive=True,context=context,count=count,flag=f'all_cell_bands_{wi}',descendants=bad.tolist()))
    return dict(records=records,rows=rows,robust_rows=robust_rows,strong_flags=strong,rewire_challenge_flags=challenge,rewire_challenge_robust_rows=challenge_rows,
        solver_decision_disagreements=len(solver_mismatches),solver_mismatches=solver_mismatches,source_family_mismatches=source_mismatches,source_strong_mismatches=strong_mismatches,source_challenge_mismatches=challenge_mismatches,canonical_naive=controls,all_preparations=P,
        interpretation='Regenerated state-choice memory with endogenous population support is distinct from closed-cell independence. Rewiring challenges require measured efficacy; no changed neighbor order alone establishes opposing instruction or physical movement.')


def provenance(cfg,initial,precheck,check):
    source=Path(cfg['source']['root']);manifest=json.loads((source/'manifest.json').read_text())['files']
    for name,pin in cfg['source']['hashes'].items():check('source_pin/'+name,sha(source/name)!=pin)
    for name,pin in manifest.items():check('source_manifest/'+name,sha(source/name)!=(pin['sha256'] if isinstance(pin,dict) else pin))
    read=lambda name:json.loads((source/name).read_text())
    parent,paudit,pverification=read('result.json'),read('independent_audit.json'),read('verification.json')
    check('source_qualified',not(parent['complete'] and parent['numerical_pass'] and paudit['qualified'] and pverification['passed']))
    parent_cfg=read('registration.json')
    for name in ['parameters','ligand_parameters','initial_cell','common_signal']:check('unchanged/'+name,cfg[name]!=parent_cfg[name])
    with np.load(source/'initial.npz',allow_pickle=False) as data:
        check('initial/source_fields',set(initial)!=set(data.files))
        for name in data.files:check('initial/source/'+name,name not in initial or not np.array_equal(initial[name],data[name]))
    n,P=cfg['cells'],cfg['populations'];B=bounds(cfg['parameters'])
    check('source/ids',not np.array_equal(initial['ids'],np.arange(P)));check('source/volumes',not np.array_equal(initial['capacities'],np.ones(n)))
    codes=bands(initial['source_windows'],B);check('source/codes',not np.array_equal(codes,initial['source_codes']))
    stable=np.full((2,P,n),-1,int)
    for code in [0,1]:stable[(codes==code).all(1)]=code
    check('source/stable_codes',not np.array_equal(initial['stable_codes'],stable))
    opposing=((codes==0).sum(-1)>=2)&((codes==1).sum(-1)>=2)
    check('source/formation_opposing',not np.array_equal(initial['formation_opposing'],opposing.all(1)))
    V=initial['capacities'];x,F=initial['x'],initial['F'];q=ligand_source(cfg,x[...,1]);k=cfg['ligand_parameters']['kdf']
    Q=(F*V).sum(-1);den=np.maximum.reduce([np.broadcast_to(initial['initial_total'],Q.shape),abs(initial['production']),abs(initial['degradation'])])
    check('source/global_ligand_budget',float((abs(Q-initial['initial_total']-initial['production']+initial['degradation'])/den).max()),cfg['limits']['relative_ligand_budget'])
    native=geometry(V,np.arange(n),cfg['diffusivity']);L=native['laplacian']
    frozen=np.linalg.solve(k*np.eye(n)-L,q.reshape(-1,n).T).T.reshape(F.shape)
    diag=dict(stable_N_per_clock=(stable==0).sum((1,2)),stable_G_per_clock=(stable==1).sum((1,2)),stable_other_per_clock=(stable<0).sum((1,2)),
        source_retained_count=initial['formation_opposing'].sum(-1),initial_F_min=F.min(-1),initial_F_max=F.max(-1),local_initial_dF=q-k*F+F@L.T,
        shared_initial_dF=(q@V/V.sum())[...,None]-k*F,frozen_secretion_local_equilibrium=frozen,frozen_secretion_shared_equilibrium=q@V/(k*V.sum()),
        frozen_secretion_caveat='Only ligand equilibria with source N held fixed; nonlinear regulatory endpoints remain unobserved. No dose, duration, topology or selection is changed using these diagnostics.')
    compare(check,'precheck/source_diagnostics',precheck['source_diagnostics'],clean(diag),1e-12)
    check('precheck/source_pins',precheck['source_hashes']!=cfg['source']['hashes'])
    check('precheck/manifest_count',precheck['source_manifest_file_count']!=len(manifest))
    check('precheck/passed',not precheck['passed']);check('precheck/no_solves',precheck['new_trajectory_integrations']!=0 or precheck['new_root_searches']!=0)
    check('precheck/permutation_hash',precheck['permutation_sha256']!=hashlib.sha256(json.dumps(cfg['permutation'],separators=(',',':')).encode()).hexdigest())
    capacities,ancestor=V.copy(),np.arange(n);geometries=[]
    for generation in range(3):
        native=geometry(capacities,ancestor,cfg['diffusivity']);rewired=geometry(capacities,ancestor,cfg['diffusivity'],True,cfg['permutation'])
        def spectrum(g):return -np.linalg.eigvalsh(g['K']/np.sqrt(capacities[:,None]*capacities[None,:]))[::-1]
        geometries.append(dict(generation=generation,capacities=capacities.copy(),ancestor=ancestor.copy(),order=rewired['order'],native_K=native['K'],rewired_K=rewired['K'],native_eigenvalues=spectrum(native),rewired_eigenvalues=spectrum(rewired),used_during_rewire=generation in [0,1]))
        capacities=np.repeat(capacities,2)*np.tile(cfg['division_fractions'],len(capacities));ancestor=np.repeat(ancestor,2)
    compare(check,'precheck/geometry_diagnostics',precheck['geometry_diagnostics'],clean(geometries),1e-12)
    check('precheck/recorded_checks',not all(c['passed'] and np.isfinite(c['value']) and c['value']<=c['limit'] for c in precheck['checks']))
    return len(manifest)


def naive_state(cfg):
    n=cfg['cells'];x=np.broadcast_to(np.asarray(cfg['initial_cell']),(2,1,n,4)).copy()
    return dict(x=x,F=np.full((2,1,n),cfg['common_signal']),capacities=np.ones(n),ids=np.array([0]),source_dt=np.zeros(2),
        source_windows=np.broadcast_to(np.asarray(cfg['initial_cell'])[:2],(2,3,1,n,2)).copy(),source_codes=np.full((2,3,1,n),2,int),stable_codes=np.full((2,1,n),-1,int),formation_opposing=np.zeros((2,1),bool),production=np.zeros((2,1)),degradation=np.zeros((2,1)),initial_total=np.array([n*cfg['common_signal']]))


def audit(root):
    started=time.perf_counter();root=Path(root);read=lambda name:json.loads((root/name).read_text())
    cfg,result,precheck=read('registration.json'),read('result.json'),read('precheck.json');checks=[]
    def check(name,value,limit=0.):
        value=float(value);limit=float(limit);checks.append(dict(name=name,value=value,limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    with np.load(root/'initial.npz',allow_pickle=False) as data:initial=dict(data)
    with np.load(root/'naive_initial.npz',allow_pickle=False) as data:
        expected=naive_state(cfg);check('naive/fields',set(data.files)!=set(expected))
        for name,value in expected.items():check('naive/'+name,not np.array_equal(data[name],value))
    parent_count=provenance(cfg,initial,precheck,check)
    repo=Path(__file__).resolve().parents[2];sources=read('sources.json')
    required_sources={'embryo/endogenous_identity.py','benchmarks/stage_response/endogenous_identity.py',
        'benchmarks/stage_response/endogenous_identity_readouts.py','benchmarks/stage_response/endogenous_identity_audit.py',
        'benchmarks/stage_response/endogenous_identity_precheck.py','benchmarks/stage_response/endogenous_identity_plot.py',
        'tests/test_endogenous_identity.py','tests/test_endogenous_identity_readouts.py','tests/test_endogenous_identity_audit.py','tests/test_endogenous_identity_runner.py',
        'docs/endogenous_identity_protocol.json','docs/endogenous_identity.md','docs/endogenous_identity_precheck.json',
        'embryo/identity_common_garden.py','embryo/growing_local_transport.py','embryo/noise_formation.py','embryo/tristable.py',
        'benchmarks/stage_response/source_snapshot.py','benchmarks/stage_response/fresh_identity_audit.py'}
    check('sources/coverage',set(sources)!=required_sources)
    for name,pin in sources.items():check('sources/current/'+name,sha(repo/name)!=pin);check('sources/snapshot/'+name,sha(root/'source'/name)!=pin)
    check('precheck/protocol',precheck['protocol_sha256']!=sha(root/'registration.json'));check('precheck/generator',precheck['generator_sha256']!=sha(repo/'benchmarks/stage_response/endogenous_identity_precheck.py'))
    check('precheck/frozen_receipt',sha(root/'precheck.json')!=sources['docs/endogenous_identity_precheck.json'])
    planned=tasks(cfg);launch=read('launch.json');compare(check,'launch/tasks',launch['tasks'],planned)
    check('launch/protocol',launch['protocol_sha256']!=sha(root/'registration.json'));check('launch/manifest',launch['parent_manifest_files']!=parent_count)
    check('bounded/cases',len(planned)!=cfg['maximum_case_paths']);check('bounded/segments',5*len(planned)!=cfg['maximum_segments'])
    check('case_files/coverage',{p.stem for p in (root/'cases').glob('*.npz')}!={t['key'] for t in planned})
    records={r['key']:r for r in result['cases']};check('case_records/coverage',len(records)!=len(result['cases']) or set(records)!={t['key'] for t in planned})
    for task in planned:
        row=records.get(task['key'])
        if row is None:continue
        for name,value in task.items():check('case_record/'+task['key']+'/'+name,row.get(name)!=value)
        check('case_record/'+task['key']+'/success',not row['success'])
        check('case_record/'+task['key']+'/hash',row['sha256']!=sha(root/'cases'/(task['key']+'.npz')))
        check('case_record/'+task['key']+'/segments',len(row['segments'])!=5 or any(not(s['success'] and s['reached_end']) for s in row['segments']))
    for name,pin in result['artifact_hashes'].items():check('artifact/'+name,sha(root/name)!=pin)
    values,maxima=collect(cfg,initial,root,check);out=observations(cfg,initial,values)
    for name,value in out.items():compare(check,'reported/'+name,result[name],clean(value),1e-10)
    numerical=[]
    def gate(name,value,limit):numerical.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    lim=cfg['limits']
    for name,limit in [('source',0.),('rhs',lim['independent_rhs']),('window',lim['independent_window']),('event',0.),('event_conservation',lim['event_conservation']),
        ('physical_box',lim['physical_box']),('gene_budget',lim['relative_gene_budget']),('ligand_budget',lim['relative_ligand_budget']),('global_ligand',lim['relative_ligand_budget']),
        ('exchange_sum',lim['transport_conservation']),('transport_sum',lim['transport_conservation']),('shared_spread',lim['shared_spread']),('geometry',lim['transport_spectrum']),
        ('spectrum',lim['transport_spectrum']),('jacobian',lim['independent_jacobian']),('count_prefix',0.),('rewire_prefix',0.),('solver_path',lim['solver_path']),('solver_window',lim['solver_window']),('reference_replay',lim['reference_replay'])]:gate(name,maxima[name],limit)
    gate('solver_decision_disagreements',out['solver_decision_disagreements'],lim['solver_decision_disagreements'])
    numerical_pass=all(c['passed'] for c in numerical)
    check('reported/complete',not result['complete']);check('reported/version',result['version']!=cfg['version']);check('reported/numerical',bool(result['numerical_pass'])!=numerical_pass)
    check('reported/protocol',result['protocol_sha256']!=sha(root/'registration.json'));check('reported/checks',not all(c['passed'] for c in result['checks']))
    for name,value in [('trajectory_count',len(planned)),('segments',5*len(planned)),('solver_segments',5*len(planned)),('source_chemical_preparations',cfg['populations']),('new_chemical_preparations',0),('new_developmental_histories',0),('canonical_naive_paths',16),('parent_manifest_files',parent_count)]:check('reported/'+name,result[name]!=value)
    for ci,c in enumerate(result['checks']):check('reported/check_truth/'+str(ci),bool(c['passed'])!=bool(np.isfinite(c['value']) and c['value']<=c['limit']))
    passed=all(c['passed'] for c in checks)
    return clean(dict(version='endogenous-identity-independent-audit-v1',passed=passed,numerical_pass=numerical_pass,qualified=passed and numerical_pass,
        checks=checks,numerical_checks=numerical,maxima=maxima,rows=out['rows'],robust_rows=out['robust_rows'],rewire_challenge_robust_rows=out['rewire_challenge_robust_rows'],
        solver_disagreements=out['solver_mismatches'],source_sensitive=dict(families=out['source_family_mismatches'],primary=out['source_strong_mismatches'],challenge=out['source_challenge_mismatches']),
        parent_manifest_files=parent_count,registration_sha256=sha(root/'registration.json'),result_sha256=sha(root/'result.json'),elapsed_seconds=time.perf_counter()-started,new_integrations=0,new_root_searches=0,
        limitations=cfg['scope']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args();result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(qualified=result['qualified'],checks=len(result['checks']),numerical_checks=len(result['numerical_checks']),failures=[c for c in result['checks']+result['numerical_checks'] if not c['passed']])))
    raise SystemExit(0 if result['qualified'] else 1)
