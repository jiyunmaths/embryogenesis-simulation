"""Exact nested planar midpoint refinement and short fixed-bond comparison."""
from fractions import Fraction
import argparse
import json
from pathlib import Path
import time
import numpy as np

from benchmarks.rim_graded_subdivision import audit, quality, sha
from embryo.vertex_doublet import signed_volume_gradient
from embryo.vertex_mechanics_budgeted import VertexDoublet
from embryo.curved_contact_mesh_audit import BROADPHASE_PATH, BROADPHASE_SHA256

PARENT=Path('archive/study-launches/2026-11-15-rim-strip-retriangulation-v1/high_dt010_candidate.npz')
PROTOCOL=Path('docs/rim_uniform_refinement_protocol.md')


def uniform_refine(x,cells,interface):
    """One map for all interfaces and each incident free surface."""
    points=[p.copy() for p in x]; edges={}
    def split(faces):
        out=[]
        for a,b,c in np.asarray(faces,dtype=int):
            mids=[]
            for i,j in ((a,b),(b,c),(c,a)):
                key=tuple(sorted((int(i),int(j))))
                if key not in edges:
                    edges[key]=len(points); points.append((x[key[0]]+x[key[1]])/2)
                mids.append(edges[key])
            ab,bc,ca=mids
            out.extend([[a,ab,ca],[ab,b,bc],[ca,bc,c],[ab,bc,ca]])
        return np.asarray(out,dtype=int)
    newcells=[split(f) for f in cells]; newinterface=split(interface)
    return np.asarray(points),newcells,newinterface,edges


def plain(v):
    if isinstance(v,np.generic):return v.item()
    if isinstance(v,np.ndarray):return v.tolist()
    if isinstance(v,dict):return {k:plain(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return [plain(x) for x in v]
    return v


def energy(a):return sum(a['free_areas'])+2.4*sum(a['interface_areas'].values())


def children_match(parents,children,edges):
    expected=[]
    for a,b,c in np.asarray(parents,dtype=int):
        ab=edges[tuple(sorted((int(a),int(b))))]
        bc=edges[tuple(sorted((int(b),int(c))))]
        ca=edges[tuple(sorted((int(c),int(a))))]
        expected.extend([[a,ab,ca],[ab,b,bc],[ca,bc,c],[ab,bc,ca]])
    return np.array_equal(np.asarray(expected,dtype=int),children)


def run_path(x,cells,interface,targets,out):
    model=VertexDoublet(x,cells,interface,gamma_medium=1.,gamma_contact=2.4,mobility=.05,
        target_volumes=targets,minimum_triangle_quality=.05,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
    states=[x.copy()]; audits=[audit(x,cells,interface)]; records=[]; clock=Fraction(0); issue=None; rejected=[]
    horizon=Fraction(1,128); dt=Fraction(1,1024)
    while clock<horizon:
        if len(records)>=2048:issue='accepted step budget exhausted';break
        req=min(dt,horizon-clock)
        rf=float(req)
        if Fraction.from_float(rf)>req:rf=np.nextafter(rf,0.)
        try:candidate,record=model.step(states[-1],rf)
        except Exception as exc:
            issue=type(exc).__name__+': '+str(exc); rejected=plain(getattr(exc,'attempts',[]));break
        inc=Fraction.from_float(float(record['accepted_dt']))
        if inc<=0 or inc>req:raise ValueError('invalid accepted time increment')
        clock+=inc; record=plain(record); record.update(clock_numerator=str(clock.numerator),clock_denominator=str(clock.denominator))
        records.append(record);states.append(candidate.copy());audits.append(audit(candidate,cells,interface))
        if not audits[-1]['passed']:issue='accepted mesh audit failed';break
        if record['accepted_dt']<1e-8:issue='accepted step below 1e-8';break
    gates=dict(completed=clock==horizon and issue is None,embedded=all(a['passed'] for a in audits),
        quality=all(r['minimum_triangle_quality']>=.05 for r in records),
        volume=all(r['maximum_volume_relative_error']<=1e-10 for r in records),
        energy=all(r['energy_change']<=1e-11 for r in records),
        dissipation=all(abs((r['energy_before']-r['energy_after'])-r['accepted_dt']*r['dissipation_rate'])<=r['energy_accounting_tolerance'] for r in records))
    with out.open('xb') as f:np.savez_compressed(f,states=np.asarray(states),cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=interface)
    return dict(clock=str(clock),time=float(clock),issue=issue,rejected_attempts=rejected,records=records,
        audits=audits,gates={k:bool(v) for k,v in gates.items()},states_sha256=sha(out))


def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    inputs=[PARENT,Path('archive/study-launches/2026-11-15-rim-strip-retriangulation-v1/result.json'),
        Path('archive/study-launches/2026-11-15-rim-strip-retriangulation-v1/independent_static_audit.json')]
    sources=[Path(__file__),PROTOCOL,Path('benchmarks/rim_graded_subdivision.py'),Path('embryo/vertex_doublet.py'),
        Path('embryo/vertex_mechanics_budgeted.py'),Path('embryo/vertex_mechanics_fast.py'),Path('embryo/curved_contact_mesh_audit.py'),Path('embryo/vertex_intersection.py'),
        Path('tests/test_rim_uniform_refinement.py'),BROADPHASE_PATH]
    pins={str(p.resolve()):sha(p) for p in inputs+sources}
    if sha(BROADPHASE_PATH)!=BROADPHASE_SHA256:raise ValueError('archived broadphase hash mismatch')
    prior=json.loads(inputs[1].read_text()); review=json.loads(inputs[2].read_text())
    if sha(PARENT)!=prior['cases']['high_dt010']['candidate_sha256'] or not review['passed'] or sha(inputs[1])!=review['static_report_sha256']:
        raise ValueError('prior static qualification or candidate pin failed')
    with np.load(PARENT,allow_pickle=False) as z:
        x=z['vertices'].copy(); cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]; interface=z['interface_faces'].copy()
    y,newcells,newinterface,edges=uniform_refine(x,cells,interface)
    t0=time.monotonic(); a=audit(x,cells,interface); b=audit(y,newcells,newinterface)
    vols=np.array(a['volumes']); newvols=np.array(b['volumes']); L=float(np.mean(vols)**(1/3))
    err=max((float(np.linalg.norm(y[k]-(x[i]+x[j])/2)) for (i,j),k in edges.items()),default=0.)
    q=float(min(np.min(quality(y,f)) for f in newcells)); ea,eb=energy(a),energy(b)
    static_gates=dict(base_embedded=a['passed'],refined_embedded=b['passed'],
      original_vertices=np.array_equal(x,y[:len(x)]),midpoints=err<=1e-14*L,
      oriented_children=all(children_match(u,v,edges) for u,v in zip(cells,newcells)) and children_match(interface,newinterface,edges),
      quality=q>=.05,volume=float(np.max(np.abs((newvols-vols)/vols)))<=1e-12,energy=abs(eb-ea)/abs(ea)<=1e-12)
    report=dict(scope='one nested geometric doublet; fixed bonds only',pins_before=pins,static=dict(
      gates={k:bool(v) for k,v in static_gates.items()},base=a,refined=b,base_vertices=len(x),refined_vertices=len(y),
      L=L,refined_minimum_quality=q,relative_volume_change=((newvols-vols)/vols).tolist(),relative_energy_change=(eb-ea)/ea,
      elapsed_seconds=time.monotonic()-t0),paths={})
    with (out/'refined.npz').open('xb') as f:np.savez_compressed(f,vertices=y,cell_faces_0=newcells[0],cell_faces_1=newcells[1],interface_faces=newinterface,original_vertices=x)
    report['static']['refined_sha256']=sha(out/'refined.npz')
    with (out/'static.json').open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print('static',report['static']['gates'],'elapsed',time.monotonic()-t0,flush=True)
    if all(static_gates.values()):
        for label,xx,cc,ii in [('coarse',x,cells,interface),('fine',y,newcells,newinterface)]:
            t=time.monotonic();report['paths'][label]=run_path(xx,cc,ii,vols,out/(label+'.npz'))
            print(label,report['paths'][label]['gates'],'steps',len(report['paths'][label]['records']),'seconds',time.monotonic()-t,flush=True)
        if all(all(p['gates'].values()) for p in report['paths'].values()):
            with np.load(out/'coarse.npz') as z:coarse=z['states'][-1]
            with np.load(out/'fine.npz') as z:fine=z['states'][-1]
            ac=report['paths']['coarse']['audits'][-1]; af=report['paths']['fine']['audits'][-1]
            dc=list(ac['interface_areas'].values())[0]-list(af['interface_areas'].values())[0]
            de=energy(ac)-energy(af); initial_area=list(a['interface_areas'].values())[0]
            report['endpoint']=dict(initial_contact_area=initial_area,coarse_contact_area=list(ac['interface_areas'].values())[0],
              fine_contact_area=list(af['interface_areas'].values())[0],signed_contact_area_difference=dc,
              absolute_contact_area_difference_over_initial=abs(dc)/initial_area,coarse_energy=energy(ac),fine_energy=energy(af),
              coarse_free_area_change=sum(ac['free_areas'])-sum(a['free_areas']),fine_free_area_change=sum(af['free_areas'])-sum(a['free_areas']),
              coarse_total_energy_change=energy(ac)-ea,fine_total_energy_change=energy(af)-ea,
              signed_energy_difference=de,absolute_energy_difference_over_initial=abs(de)/abs(ea),
              inherited_vertex_max_displacement_difference_scaled=float(np.max(np.linalg.norm(coarse-fine[:len(coarse)],axis=1))/L),
              contact_area_agrees=abs(dc)<=.05*initial_area,energy_agrees=abs(de)<=1e-4*abs(ea))
    report['pins_after']={p:sha(p) for p in pins};report['pins_unchanged']=report['pins_after']==pins
    with (out/'result.json').open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();run(a.output)
