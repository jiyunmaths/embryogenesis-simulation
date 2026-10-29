"""Full-network kinetics and parameterized continuation assays (CPU only)."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import multiprocessing
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

from .kinetics import Kinetics
from .continuation import fixed_parameter, trace
from .frozen_assays import digest, write


class Network:
    def __init__(self,delta,volumes,beta=2.,da=.02,db=.55,parameter='rho',
                 rho=0.,kappa=0.,coupling=1.,parameter_scale=.05):
        self.delta=np.asarray(delta);self.volumes=np.asarray(volumes)
        self.n=len(volumes);self.size=2*self.n;self.beta=beta
        self.diffusion=np.array([da,db]);self.parameter=parameter
        self.rho=rho;self.kappa=kappa;self.coupling=coupling
        self.parameter_scale=parameter_scale;self.log_scale=np.sqrt(self.size)
        self.kinetics=Kinetics(kappa=kappa,beta=beta)

    def coefficients(self,p):
        return (p if self.parameter=='rho' else self.rho,
                p if self.parameter=='coupling' else self.coupling)

    def rhs(self,state,p):
        rho,s=self.coefficients(p);y=np.asarray(state).reshape(2,self.n)
        result=self.kinetics.network_rhs(y,s*self.delta,self.diffusion)
        result[0]+=rho
        return result.ravel()

    def jacobian(self,state,p):
        _,s=self.coefficients(p);y=np.asarray(state).reshape(2,self.n)
        a,b=y;h=1+self.kappa*a*a
        return np.block([[np.diag(2*a/(b*h*h)-1)+s*self.diffusion[0]*self.delta,np.diag(-a*a/(b*b*h))],
                         [np.diag(2*self.beta*a),-self.beta*np.eye(self.n)+s*self.diffusion[1]*self.delta]])

    def parameter_derivative(self,state):
        if self.parameter=='rho':return np.r_[np.ones(self.n),np.zeros(self.n)]
        y=np.asarray(state).reshape(2,self.n)
        return (self.diffusion[:,None]*(y@self.delta.T)).ravel()

    def pack(self,state,p):return np.r_[np.log(np.asarray(state).ravel())/self.log_scale,p/self.parameter_scale]

    def unpack(self,z):return np.exp(self.log_scale*z[:-1]),z[-1]*self.parameter_scale

    def residual(self,z):
        state,p=self.unpack(z)
        return self.rhs(state,p)/state

    def derivative(self,z):
        state,p=self.unpack(z);f=self.rhs(state,p)
        J=(self.jacobian(state,p)*state[None,:]/state[:,None]-np.diag(f/state))*self.log_scale
        return np.column_stack([J,self.parameter_derivative(state)/state*self.parameter_scale])

    def uniform(self,p):
        rho,_=self.coefficients(p)
        if self.kappa==0:a=1+rho
        else:a=brentq(lambda a:rho+1/(1+self.kappa*a*a)-a,1e-14,max(rho+2,2))
        return np.r_[np.full(self.n,a),np.full(self.n,a*a)]

    def measurements(self,state,p):
        eig=np.linalg.eigvals(self.jacobian(state,p))
        return dict(parameter=float(p),residual=float(abs(self.rhs(state,p)).max()),
                    growth=float(eig.real.max()),unstable_modes=int(sum(eig.real>1e-7)),
                    log_contrast=float(np.std(np.log(state[:self.n]))),
                    uniform_distance=float(np.sqrt(np.mean(np.log(state/self.uniform(p))**2))))


def refine_event(model,za,zb,kind):
    initial=(za+zb)/2
    def critical(z):
        state,p=model.unpack(z);eig=np.linalg.eigvals(model.jacobian(state,p))
        if kind=='fold':
            candidates=eig[np.abs(eig.imag)<1e-6]
        else:
            candidates=eig[eig.imag>1e-6]
        if not len(candidates):return 1e3
        return candidates[np.argmin(abs(candidates.real))].real
    def equations(z):return np.r_[model.residual(z),critical(z)]
    solved=root(equations,initial,tol=1e-10)
    state,p=model.unpack(solved.x)
    if np.max(abs(equations(solved.x)))>1e-7:
        return dict(kind=kind,resolved=False,message=solved.message)
    J=model.jacobian(state,p);u,sv,vh=np.linalg.svd(J)
    v=vh[-1];left=u[:,-1];epsilon=1e-4
    curvature=(model.jacobian(state+epsilon*v,p)@v-model.jacobian(state-epsilon*v,p)@v)/(2*epsilon)
    eig=np.linalg.eigvals(J)
    return dict(kind=kind,resolved=True,state=state.tolist(),**model.measurements(state,p),
                equation_residual=float(np.max(abs(equations(solved.x)))),
                smallest_singular=float(sv[-1]),next_singular=float(sv[-2]),
                transversality=float(left@model.parameter_derivative(state)),
                curvature=float(left@curvature),critical_eigenvalue=[float(x) for x in [eig[np.argmin(abs(eig.real))].real,eig[np.argmin(abs(eig.real))].imag]])


def branch(model,start,settings,step):
    initial=fixed_parameter(model.residual,model.derivative,model.pack(start,settings['start']),settings['start']/model.parameter_scale)
    def stop(z):
        state,p=model.unpack(z)
        return np.std(np.log(state[:model.n]))<settings['uniform_stop']
    traced=trace(model.residual,model.derivative,initial,
                 np.array(settings['bounds'])/model.parameter_scale,
                 direction=settings['direction'],step=step,min_step=settings['min_step'],
                 max_points=settings['max_points'],stop=stop)
    points=traced['points'];states=[];rows=[];spectra=[]
    for z in points:
        y,p=model.unpack(z);states.append(y);rows.append(model.measurements(y,p));spectra.append(np.linalg.eigvals(model.jacobian(y,p)))
    events=[]
    for i in range(1,len(points)):
        if traced['tangents'][i-1,-1]*traced['tangents'][i,-1]<0:
            events.append(dict(index=i,**refine_event(model,points[i-1],points[i],'fold')))
        elif rows[i-1]['growth']*rows[i]['growth']<0:
            near=spectra[i][np.argmax(spectra[i].real)]
            if abs(near.imag)>1e-6:events.append(dict(index=i,**refine_event(model,points[i-1],points[i],'hopf_candidate')))
    anchors=[]
    for value in settings['anchors']:
        for i in range(1,len(points)):
            p0,p1=rows[i-1]['parameter'],rows[i]['parameter']
            if not min(p0,p1)-1e-12<=value<=max(p0,p1)+1e-12 or abs(p1-p0)<1e-14:continue
            fraction=(value-p0)/(p1-p0);guess=points[i-1]+fraction*(points[i]-points[i-1])
            z=fixed_parameter(model.residual,model.derivative,guess,value/model.parameter_scale)
            y,p=model.unpack(z)
            if any(abs(a['parameter']-value)<1e-12 and np.max(abs(np.log(y/a['state'])))<1e-6 for a in anchors):continue
            anchors.append(dict(state=y.tolist(),**model.measurements(y,p)))
    return dict(rows=rows,events=events,anchors=anchors,termination=traced['termination'],rejected_steps=traced['rejected_steps']),dict(states=np.array(states),coordinates=points,tangents=traced['tangents'],spectra=np.array(spectra),steps=traced['steps'],augmented_min_singular=traced['augmented_min_singular'])


def uniform_analysis(model,settings):
    grid=np.linspace(*settings['bounds'],201);rows=[];crossings=[]
    for p in grid:rows.append(model.measurements(model.uniform(p),p))
    for a,b in zip(rows[:-1],rows[1:]):
        if a['growth']*b['growth']<0:
            value=brentq(lambda p:model.measurements(model.uniform(p),p)['growth'],a['parameter'],b['parameter'],xtol=1e-13)
            crossings.append(model.measurements(model.uniform(value),value))
    return dict(rows=rows,crossings=crossings)


def prepare(config_path,output):
    config=json.loads(Path(config_path).read_text())
    if output.exists():raise FileExistsError(output)
    parent=Path(config['parent']);assessment=Path(config['assessment']);accepted=json.loads(assessment.read_text())
    assert accepted['scoped_numerical_acceptance']
    assert digest(parent/'protocol.json')==accepted['protocol_sha256']
    assert digest(accepted['review_path'])==accepted['review_sha256']
    review=json.loads(Path(accepted['review_path']).read_text())
    assert digest(parent/'summary.json')==review['summary_sha256']
    prior=json.loads((parent/'protocol.json').read_text())
    pins={str(p.resolve()):digest(p) for p in [Path(config_path),assessment,parent/'protocol.json',parent/'summary.json',Path(accepted['review_path'])]}
    for name in config['sources']:pins[str(Path(name).resolve())]=digest(name)
    jobs=[]
    for j in prior['jobs']:
        source=Path(j['intact_source']);assert digest(source)==prior['input_sha256'][str(source)]
        pins[str(source)]=digest(source)
        with np.load(source) as z:
            delta=z['delta'];vol=z['volumes'];conductance=vol[:,None]*delta
            assert delta.shape==(16,16) and np.all(vol>0)
            assert np.max(abs(delta.sum(axis=1)))<1e-10 and np.max(abs(conductance-conductance.T))<1e-10
            assert np.min(delta-np.diag(np.diag(delta)))>=-1e-14
            states={arm:z[arm+'_control'][0].tolist() for arm in config['starts']}
            jobs.append(dict(key=j['job_key'],history=j['seed'],branch=j['branch'],level=j['level'],delta=delta.tolist(),volumes=vol.tolist(),ids=z['ids'].tolist(),states=states,beta=j['beta'],da=j['da'],db=j['db']))
    output.mkdir(parents=True)
    write(output/'protocol.json',dict(config=config,jobs=jobs,sha256=pins,independent_histories=[1101,1102,1103],new_histories=0))
    source_root=output/'source_snapshot'
    for name in config['sources']+[str(config_path)]:
        dest=source_root/name;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(Path(name).read_bytes())
    write(output/'status.json',dict(state='prepared',protocol_sha256=digest(output/'protocol.json')))


def worker(task):
    folder,job,settings,start_name,step=task;folder=Path(folder);folder.mkdir()
    model=Network(job['delta'],job['volumes'],job['beta'],job['da'],job['db'],parameter=settings['parameter'],rho=settings['rho'],kappa=settings['kappa'],coupling=settings['coupling'],parameter_scale=settings['parameter_scale'])
    start=np.array(job['states'][start_name]).ravel()
    result,arrays=branch(model,start,settings,step)
    result.update(job={k:job[k] for k in ['key','history','branch','level']},settings=settings,start_name=start_name,step=step,uniform=uniform_analysis(model,settings))
    np.savez_compressed(folder/'branch.npz',**arrays)
    result['arrays_sha256']=digest(folder/'branch.npz');write(folder/'result.json',result)
    return dict(folder=str(folder),sha256=digest(folder/'result.json'),points=len(result['rows']),termination=result['termination'])


def run(output):
    protocol=json.loads((output/'protocol.json').read_text());status=json.loads((output/'status.json').read_text())
    assert status['state']=='prepared' and status['protocol_sha256']==digest(output/'protocol.json')
    for path,h in protocol['sha256'].items():assert digest(path)==h,path
    config=protocol['config'];tasks=[];results=[];started=time.monotonic()
    for j in protocol['jobs']:
        for settings in config['slices']:
            for start in config['starts']:
                for step in config['steps']:
                    key=f"{j['key']}_{settings['name']}_{start}_ds{step:g}"
                    tasks.append((str(output/key),j,settings,start,step))
    write(output/'status.json',dict(state='running',completed=0,total=len(tasks)))
    try:
        with ProcessPoolExecutor(config['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
            for r in pool.map(worker,tasks):
                results.append(r);write(output/'status.json',dict(state='running',completed=len(results),total=len(tasks),seconds=time.monotonic()-started))
        for path,h in protocol['sha256'].items():assert digest(path)==h,path
        write(output/'summary.json',dict(results=results,seconds=time.monotonic()-started,protocol_sha256=digest(output/'protocol.json')))
        write(output/'status.json',dict(state='completed_pending_review',completed=len(results),seconds=time.monotonic()-started))
    except Exception as e:
        write(output/'status.json',dict(state='stopped',completed=len(results),error=repr(e)))
        raise
