"""Keep wet cavities as spatial fluid compartments after their cell contact vanishes."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import fields
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/"2026-12-05-moving-constrained-donor-supply"/"run.py"
PIN="a001384eb2df19c67f0de603713c8af4b2953f27a267ab78aaf7387d4f5ce073"
if hashlib.sha256(SOURCE.read_bytes()).hexdigest()!=PIN:
    raise ValueError("Moving model changed")
spec=importlib.util.spec_from_file_location("moving_constrained",SOURCE)
moving=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=moving
spec.loader.exec_module(moving)
donor=moving.donor
native_remap=donor.prior.RetainingRemap
NativeRecorder=donor.Recorder


class Registry:
    def __init__(self):
        self.identities={}
        self.ghosts={}
        self.former={}
        self.serial=0
        self.events=[]
        self.max_error=0.

    def identity(self,key):
        if key is None: return None
        key=tuple(key)
        if key not in self.identities:
            self.serial+=1
            self.identities[key]=(f"cavity-{self.serial:04d}",)*2
        return self.identities[key]

    def advect(self,transform):
        for value in self.ghosts.values():
            value["xyz"]=value["xyz"]@transform
            n=value["normal"]@np.linalg.inv(transform).T
            value["normal"]=n/np.linalg.norm(n)
            for link in value["links"]:
                link["mid"]=link["mid"]@transform
                link["length"]*=np.cbrt(abs(np.linalg.det(transform)))

    def add(self,source,i,values,t):
        original=source.pairs[i]
        key=self.identity(original)
        if key in self.ghosts:
            return key
        self.identities[key]=key
        self.former[original]=key
        links=[]
        for e in np.flatnonzero((source.edge==i).any(axis=1)):
            a,b=source.edge[e]
            j=b if a==i else a
            links.append(dict(neighbor=source.pairs[j],mid=(source.xyz[a]+source.xyz[b])/2,
                              length=float(source.length[e])))
        self.ghosts[key]=dict(xyz=source.xyz[i].copy(),normal=source.normals[i].copy(),
                              cells=source.cells[i].copy(),area=float(source.areas[i]),links=links)
        self.identities.pop(original,None)
        self.events.append(dict(t=float(t),old_contact=original,compartment=key,
                                water=float(values[i,0]),salt=float(values[i,1]),
                                xyz=source.xyz[i].tolist(),neighbors=len(links),recipients=1))
        return key

    def augment(self,g,normals,offsets):
        keys=list(self.ghosts)
        if not keys: return
        n_original=len(g.pairs)
        ghost=[self.ghosts[key] for key in keys]
        g.pairs=list(g.pairs)+keys
        for name,extra in (
                ("xyz",[r["xyz"] for r in ghost]),("normals",[r["normal"] for r in ghost]),
                ("cells",[r["cells"] for r in ghost]),("areas",[r["area"] for r in ghost])):
            setattr(g,name,np.concatenate((getattr(g,name),np.asarray(extra))))
        env=offsets
        # The caller supplies the envelope in normalized geometry coordinates.
        g.outer_base=np.vstack((g.outer_base,env-g.xyz[n_original:]@normals.T))
        geo=moving_geo
        cap=geo.CAP_HEIGHT
        sphere=(1.+cap*cap)/(2.*cap)
        shift=sphere-cap
        cos=abs(g.normals[n_original:]@normals.T)
        slopes=np.where(cos>=shift/sphere,sphere-shift*cos,np.sqrt(np.maximum(0.,1.-cos*cos)))
        g.outer_slope=np.vstack((g.outer_slope,slopes))
        g.rim=np.r_[g.rim,np.zeros(len(keys),dtype=bool)]
        index={key:i for i,key in enumerate(g.pairs)}
        edges,lengths,zvals,dvals=[],[],[],[]
        seen=set(map(tuple,map(sorted,g.edge.tolist())))
        for key,value in self.ghosts.items():
            a=index[key]
            for old in value["links"]:
                neighbor=old["neighbor"]
                b=index.get(neighbor)
                if b is None:
                    b=index.get(self.former.get(neighbor))
                if b is None or a==b or tuple(sorted((a,b))) in seen: continue
                n,m=g.normals[a],g.normals[b]
                direction=np.cross(n,m)
                norm=np.linalg.norm(direction)
                if norm<1e-7: continue
                direction/=norm
                mid=np.linalg.solve(np.stack((n,m,direction)),
                    [n@g.xyz[a],m@g.xyz[b],direction@old["mid"]])
                length=old["length"]
                start=mid-.5*length*direction
                pair=tuple(sorted((a,b)))
                center=g.xyz[list(pair)]-start
                z=center@direction
                dist=np.linalg.norm(center-z[:,None]*direction,axis=1)
                edges.append(pair); lengths.append(length); zvals.append(z); dvals.append(dist)
                seen.add(pair)
        if edges:
            g.edge=np.vstack((g.edge,np.asarray(edges,dtype=int)))
            g.length=np.r_[g.length,lengths]
            g.z=np.vstack((g.z,zvals))
            g.d=np.vstack((g.d,dvals))


class Remap:
    def __init__(self,native,geo,active,margin,age):
        self.fallback=native_remap(native,geo,active,margin,age)
        self.active,self.geo,self.age=active,geo,age
        self.events=[]
        self.retained=np.zeros(2)
        self.global_fallback_water=0.
        self.max_residual=0.

    def __call__(self,source,dest,values):
        m=current
        if not self.active() or source is None:
            return self.fallback(source,dest,values)
        r=m.registry
        for key in source.pairs:
            r.identity(key)
        original_names=set(dest.pairs)
        renamed={}
        for i,key in enumerate(source.pairs):
            if key in r.ghosts: continue
            if key not in original_names and values[i,0]>=self.geo.WET:
                renamed[key]=r.add(source,i,values,self.age())
                for ledger in (m.record.directed_inflow,m.donor_water):
                    if key in ledger:
                        value=ledger.pop(key)
                        ledger[renamed[key]]=ledger.get(renamed[key],0.)+value
        r.augment(dest,m.bounds[0],m.bounds[1]/self.geo.R0)
        # Stable independent compartment names replace the old address only
        # for the exact remap, leaving the saved source geometry untouched.
        names=source.pairs
        source.pairs=[renamed.get(key,key) for key in names]
        try:
            placed,lost=self.fallback(source,dest,values)
        finally:
            source.pairs=names
        before=values.sum(axis=0)
        err=float(abs(placed.sum(axis=0)+lost-before).max(initial=0.))
        r.max_error=max(r.max_error,err)
        self.max_residual=max(self.max_residual,err,self.fallback.max_residual)
        self.events=r.events
        self.retained=self.fallback.retained
        return placed,lost


class Recorder(NativeRecorder):
    def __init__(self,motion):
        super().__init__()
        self.motion=motion

    def individual(self,g,t,owned,free,clear,wet):
        row=NativeRecorder.individual(g,t,owned,free,clear,wet)
        row["physical_label"]=row["label"]
        row["label"]=self.motion.registry.identity(row["label"])
        row["independent"]=tuple(row["physical_label"]) in self.motion.registry.ghosts if row["physical_label"] else False
        return row


class Motion(moving.Motion):
    def __init__(self,*args):
        super().__init__(*args)
        self.registry=Registry()
        self.record=Recorder(self)
        self.bounds=None

    def graph(self,g,normals,offsets):
        self.bounds=(normals.copy(),offsets.copy())
        return super().graph(g,normals,offsets)

    def move(self,*args):
        before=args[3]
        output=super().move(*args)
        after=output[3]
        self.registry.advect(np.linalg.solve(before,after))
        self.bounds=output[2]
        return output


def task(step):
    global current,moving_geo
    output=HERE/"persistent"
    (output/"branches").mkdir(parents=True,exist_ok=True)
    active=None
    def factory(*args):
        nonlocal active
        global current,moving_geo
        active=Motion(*args,True)
        current=active
        moving_geo=active.geo
        return active
    with patch.object(donor,"Motion",factory),patch.object(donor,"HERE",output),patch.object(donor,"END",48.), \
         patch.object(donor.prior,"RetainingRemap",Remap),patch.object(moving.solver,"HERE",HERE), \
         patch.object(moving,"HERE",HERE), \
         patch.object(moving.solver.base.EdgeNetwork,"solve_group",moving.volume_constraint):
        donor.run(step,1.)
    path=output/"branches"/f"{step:g}-1.json"
    x=json.loads(path.read_text())
    last=tuple(x["final_bulk"]["label"]) if x["final_bulk"]["label"] else None
    def to_winner(table):
        return sum(v for key,v in table.items() if active.registry.identity(key)==last)
    x.update(maintenance=True,native_support_pl=active.native_support*donor.WATER_PL,
             frozen_geometry=False,distinct_geometries=len(active.geometry_hashes),
             projections=active.projections,projection_error=active.project_error,
             min_projection_factor=active.min_factor,projection_events=active.events,
             persistent_events=active.registry.events,independent_count=len(active.registry.ghosts),
             independent_final=last in active.registry.ghosts,
             former_map=[[key,value] for key,value in active.registry.former.items()],
             identity_map=[[key,value] for key,value in active.registry.identities.items()],
             net_to_final_pl=to_winner(active.record.directed_inflow)*donor.WATER_PL,
             external_to_final_pl=to_winner(active.donor_water)*donor.WATER_PL,
             compartment_remap_error=active.registry.max_error)
    path.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
    print("persistent completed",step,x["final_bulk"],len(x["neck_failures"]),x["max_crossing"],flush=True)


if __name__=="__main__":
    destination=HERE/"qualified"
    (destination/"fixtures").mkdir(parents=True,exist_ok=True)
    with patch.dict(task.__globals__,HERE=destination):
        with ProcessPoolExecutor(max_workers=2) as pool:
            list(pool.map(task,donor.STEPS))
