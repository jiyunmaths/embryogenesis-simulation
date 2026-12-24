"""Additive experimental-target and contact calibration; no production changes."""
from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as ET
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.special import expit
from scipy.linalg import expm
from .transport import conservative_transport
from . import surface_contact_3d as model

NS={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def workbook(path):
    """Read literal/cached XLSX cells with provenance coordinates, no formulas run."""
    out={}
    with ZipFile(path) as z:
        ss=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
        rel={x.attrib['Id']:x.attrib['Target'] for x in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
        for sh in ET.fromstring(z.read('xl/workbook.xml')).find('m:sheets',NS):
            target=rel[sh.attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']]
            target=target.lstrip('/') if target.startswith('/') else 'xl/'+target
            rows={}
            for row in ET.fromstring(z.read(target)).findall('m:sheetData/m:row',NS):
                values={}
                for cell in row:
                    coord=cell.attrib['r'];kind=cell.attrib.get('t');v=cell.find('m:v',NS)
                    if kind=='inlineStr':value=''.join(cell.find('m:is',NS).itertext())
                    elif v is None:continue
                    elif kind=='s':value=ss[int(v.text)]
                    elif kind in ('str','e'):value=v.text
                    else:
                        value=float(v.text)
                        if not np.isfinite(value):raise ValueError('Nonfinite source cell')
                    values[''.join(c for c in coord if c.isalpha())]=value
                rows[int(row.attrib['r'])]=values
            out[sh.attrib['name']]=rows
    return out


def sessions(sheet):
    """Published session means plus independently recomputed raw-row means."""
    raw={};summary={}
    for i,row in sheet.items():
        if i==1:continue
        if isinstance(row.get('A'),str) and isinstance(row.get('B'),float) and isinstance(row.get('E'),float):
            raw.setdefault((row['A'],int(row['B'])),[]).append((row['D'],row['E']))
        if isinstance(row.get('F'),str) and isinstance(row.get('G'),float) and isinstance(row.get('K'),float):
            key=(row['F'],int(row['G']))
            if key in summary:raise ValueError('Duplicate session summary')
            summary[key]=dict(angle=row['H'],tension=row['K'],count=int(row['N']),row=i)
    for key,s in summary.items():
        rows=np.array(raw[key])
        if len(rows)!=s['count'] or not np.allclose(rows.mean(0),[s['angle'],s['tension']],atol=1e-10,rtol=1e-10):
            raise ValueError('Published/raw session summary mismatch: '+str(key))
    if set(raw)!=set(summary):raise ValueError('Unmatched raw sessions')
    return summary


def experimental_target(path,bootstrap=2000):
    book=workbook(path);cm=sessions(book['ExtendedDataFig1f']);cc=sessions(book['ExtendedDataFig1g'])
    common=set(cm)&set(cc);ids=sorted({x[0] for x in common});records=[]
    for embryo in ids:
        rounds=sorted(x[1] for x in common if x[0]==embryo);first,last=(embryo,rounds[0]),(embryo,rounds[-1])
        alpha=cc[last]['tension']/cm[last]['tension']
        if not 0<alpha<1:raise ValueError('Last-session target outside symmetric positive-coefficient range')
        records.append(dict(embryo=embryo,rounds=rounds,first=first[1],last=last[1],alpha=alpha,
            free_gain=.75/alpha,cm_final=cm[last]['tension'],cc_half_final=cc[last]['tension'],
            cm_fold=cm[last]['tension']/cm[first]['tension'],cc_fold=cc[last]['tension']/cc[first]['tension'],
            mean_angle_cm=cm[last]['angle'],mean_angle_cc=cc[last]['angle'],
            symmetric_angle=float(2*np.degrees(np.arccos(alpha))),n_cm=cm[last]['count'],n_cc=cc[last]['count']))
    values=np.array([x['alpha'] for x in records]);rng=np.random.default_rng(20261108)
    draws=np.median(rng.choice(values,size=(bootstrap,len(values)),replace=True),axis=1)
    alpha=float(np.median(values))
    return dict(unit='experimental embryo',n_embryos=len(ids),n_sessions=len(common),records=records,
        unmatched_cm=sorted(set(cm)-common),unmatched_cc=sorted(set(cc)-common),alpha=alpha,free_gain=.75/alpha,
        alpha_bootstrap95=np.quantile(draws,[.025,.975]).tolist(),gain_bootstrap95=np.quantile(.75/draws,[.025,.975]).tolist(),
        symmetric_angle=float(2*np.degrees(np.arccos(alpha))),bootstrap_draws=bootstrap,bootstrap_seed=20261108,
        median_cm_fold=float(np.median([x['cm_fold'] for x in records])),median_cc_fold=float(np.median([x['cc_fold'] for x in records])),
        median_session_mean_angle=float(np.median([x['mean_angle_cm'] for x in records])),
        independent_angle_validation=False)


def rim_area(medium,c,threshold=.5,azimuths=64):
    """Star-shaped midplane isocontour; no extrapolation or profile fitting."""
    x,y,z=model.coordinates(c)
    if medium.shape!=(len(x),len(y),len(z)):raise ValueError('Field shape mismatch')
    mid=.5*(medium[:,:,len(z)//2-1]+medium[:,:,len(z)//2])
    angles=np.arange(azimuths)*2*np.pi/azimuths
    radius=np.linspace(0.,x[-1],max(8,int(4*x[-1]/c.dx)+1))
    px=np.cos(angles)[:,None]*radius;py=np.sin(angles)[:,None]*radius
    points=np.stack(((px-x[0])/c.dx,(py-y[0])/c.dx))
    lines=map_coordinates(mid,points,order=1,mode='nearest',prefilter=False)
    if np.all(lines[:,0]>=threshold):return dict(resolved=True,area=0.,radii=[0.]*azimuths)
    radii=[]
    for line in lines:
        indices=np.flatnonzero((line[:-1]<threshold)&(line[1:]>=threshold))
        if line[0]>=threshold or len(indices)!=1:return dict(resolved=False,area=None,radii=[])
        k=indices[0];radii.append(float(np.interp(threshold,line[k:k+2],radius[k:k+2])))
    return dict(resolved=True,area=float(np.pi*np.mean(np.square(radii))),radii=radii)


def contact_readout(p,c):
    if p.shape[0]!=3 or not np.isfinite(p).all() or np.min(p)<-1e-12 or np.max(abs(p.sum(0)-1))>1e-10:
        raise ValueError('Expected finite simplex fields')
    shell=p[:2]*(1-p[:2]);area=float(6*np.sqrt(2)/c.epsilon*np.sum(shell[0]*shell[1])*c.dx**3)
    observed=model.observe(p,c,0.)
    caps=observed['cap']['sections']
    cap_areas=[np.pi*(s['radius']**2-s['center']**2) for s in caps if s['resolved']]
    v=np.array(observed['volumes']);centers=np.array(observed['centers']);ell=float(np.linalg.norm(centers[0]-centers[1]))
    result=dict(overlap_area=area,volumes=v.tolist(),separation=ell,
        rim_half=rim_area(p[2],c,.5),dominance=rim_area(p[2],c,1/3),
        rim_half_128=rim_area(p[2],c,.5,128),dominance_128=rim_area(p[2],c,1/3,128),
        cap_area=float(np.mean(cap_areas)) if len(cap_areas)==8 else None)
    result['overlap_g_over_P']=area
    result['overlap_g_over_D']=area/ell
    return result


def manufactured(c,radius,gap=0.):
    x,y,z=model.coordinates(c)
    rr=np.sqrt(x[:,None,None]**2+y[None,:,None]**2)
    tissue=expit(np.sqrt(2)*(radius-rr)/c.epsilon)
    a=tissue*expit(np.sqrt(2)*(z[None,None,:]-gap/2)/c.epsilon)
    b=tissue*expit(np.sqrt(2)*(-z[None,None,:]-gap/2)/c.epsilon)
    return np.stack([a,b,1-a-b])


def exchange_check(area,volumes,ell):
    """Two explicit physical interpretations, independent analytic solution."""
    if not np.isfinite([area,ell]).all() or area<0 or ell<=0:raise ValueError('Invalid geometry')
    v=np.asarray(volumes,dtype=float);initial=np.array([1.,.2]);mean=float(v@initial/v.sum());records={}
    for law,g in [('membrane_P1',area),('bulk_D1',area/ell)]:
        t=conservative_transport([[0,g],[g,0]],v);matrix=t.delta.toarray();rate=g*np.sum(1/v)
        errors=[];amount=[];minimum=[]
        for scaled in [0.,.1,1.,10.]:
            clock=scaled/rate if rate else scaled
            actual=expm(matrix*clock)@initial
            contrast=(initial[0]-initial[1])*np.exp(-rate*clock)
            exact=np.array([mean+v[1]/v.sum()*contrast,mean-v[0]/v.sum()*contrast])
            errors.append(float(np.max(abs(actual-exact))));amount.append(abs(v@actual-v@initial)/(v@initial));minimum.append(float(actual.min()))
        eig=np.linalg.eigvalsh(t.symmetric.toarray())
        records[law]=dict(g=g,decay_rate=rate,max_concentration_error=max(errors),relative_amount_error=float(max(amount)),
            minimum_concentration=min(minimum),positive_stiffness_eigenvalues=eig.tolist(),
            passed=bool(max(errors)<=1e-12 and max(amount)<=1e-12 and min(minimum)>=-1e-12 and eig.min()>=-1e-12))
    return records


def manufactured_screen():
    from scipy.integrate import quad
    from .surface_contact_screen import Settings
    records=[];epsilon=.0425
    value,error=quad(lambda s:(expit(np.sqrt(2)*s/epsilon)*(1-expit(np.sqrt(2)*s/epsilon)))**2,-30*epsilon,30*epsilon,epsabs=1e-13)
    planar=6*np.sqrt(2)*value/epsilon
    for dx in [.014,.0105]:
        c=Settings(dx=dx,free_gain=2.)
        for radius in [.15,.2]:
            base=None
            for gapratio in [0.,.25,1.,4.]:
                p=manufactured(c,radius,gapratio*epsilon)
                shell=p[:2]*(1-p[:2]);area=float(6*np.sqrt(2)/epsilon*np.sum(shell[0]*shell[1])*dx**3)
                rim=rim_area(p[2],c,.5);dominance=rim_area(p[2],c,1/3)
                if base is None:base=dict(overlap_area=area,rim_half=rim['area'],dominance=dominance['area'])
                measured=dict(overlap_area=area,rim_half=rim['area'],dominance=dominance['area'])
                if gapratio==0:
                    errors={name:abs(a/(np.pi*radius**2)-1) if a is not None else None for name,a in measured.items()}
                    passed={name:e is not None and e<=.05 for name,e in errors.items()}
                else:
                    errors={name:a/base[name] if a is not None and base[name] else None for name,a in measured.items()}
                    passed={name:e is not None and e<=.01 for name,e in errors.items()}
                records.append(dict(dx=dx,radius=radius,gap_over_epsilon=gapratio,areas=measured,
                    metric='relative_area_error' if gapratio==0 else 'gap_leak_fraction',errors=errors,passed=passed))
    exchange=exchange_check(.07,[.02,.05],.3)
    return dict(planar_area=planar,planar_error=abs(planar-1),planar_passed=abs(planar-1)<=1e-6,cases=records,
        sharp_area_passed={name:all(x['passed'][name] for x in records if x['gap_over_epsilon']==0) for name in base},
        gap_passed={name:all(x['passed'][name] for x in records if x['gap_over_epsilon']>0) for name in base},
        exchange=exchange,exchange_passed=all(x['passed'] for x in exchange.values()))
