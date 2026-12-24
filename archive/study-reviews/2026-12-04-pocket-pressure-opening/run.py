"""Test whether existing pockets can pressure-load a dry shared seam."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
import json
from math import expm1
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
SCREEN = HERE.parent/"2026-12-04-zygote-pocket-angle-screen"
NECK = HERE.parent/"2026-12-04-zygote-merger-neck"
sys.path.insert(0,str(SCREEN))
import screen

LOCK = "887ea98906c07a4e11f80234f217370d92f3b468d0ca126d440b5482984445c8"
PINS = {
    SCREEN/"checkpoint_1314.npz":"2e5275d896f755e45fc79d6984a42a34160ad8cf88b7112a2b1944085db8e9cb",
    SCREEN/"checkpoint_1315.npz":"6f6a9992efa1ae2e416b9a513cde49687098b38fd9c8c9b8402f3c85edc6038f",
    SCREEN/"closest_approaches.json":"3483543f4d8854682adc367f6dddf35e6efc65ec323d0c036c61b07b1383ad3a",
    SCREEN/"screen.py":"b59d9ee6f1bd5d1bd855a7e7b092759fd1c517ea2b17c91824e60264b2522bd7",
    SCREEN/"prepare.py":"3e68607873f44f74cf04bcceb610e6e53338802ba449d0f18f047d04614fce2d",
    NECK/"run.py":"c0699a89902fea4426485aa51774ea44dfc5d662b61611374d67c0e44d2dbb83",
}
START, END, SAMPLE = 18., 30., .005
WALL_TIME, RESISTANCE, DECAY = .25, .02, .02
SETUPS = {"tight":(.50,False), "native":(.80,False), "preconditioned":(.50,True)}
LEVELS = ((.005,256),(.0025,512))


def import_file(name,path):
    spec = importlib.util.spec_from_file_location(name,path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def references():
    for source,digest in PINS.items():
        if hashlib.sha256(source.read_bytes()).hexdigest()!=digest:
            raise ValueError(f"Source changed: {source}")
    model,geo = screen.load()
    prep = import_file("pressure_neck_prepare",NECK/"prepare.py")
    with patch.dict(sys.modules,{"prepare":prep}):
        neck = import_file("pressure_neck_run",NECK/"run.py")
    return model,geo,neck


def precondition(model,geo,stream):
    previous = None
    fluid = stress = None
    for row in stream:
        g = row["g"]
        if previous is None:
            fluid = np.zeros_like(row["fluid"])
            stress = row["stress"].copy()
        elif g is not previous:
            fluid,_ = geo.remap(previous,g,fluid)
            near = ((g.xyz[:,None,:]-previous.xyz[None,:,:])**2).sum(axis=2).argmin(axis=1)
            stress = stress[near]
        if row["t"]==START:
            return fluid,stress
        fluid,stress,*_ = model.hydraulic(g,fluid,stress,row["supply"],row["load"],row["rho"],
                                          row["seal"],row["dt"],.0125,model.ARMS["full"])
        previous = g
    raise ValueError("The reconditioned state did not reach t=18")


class Local:
    def __init__(self,model,geo,neck,seed,setup,n):
        self.model,self.geo,self.neck = model,geo,neck
        self.slack,pre = SETUPS[setup]
        screen.params(model,geo,35,self.slack)
        stream = screen.snapshots(geo,seed)
        self.row = next(s for s in stream if s["t"]==START)
        self.g = g = self.row["g"]
        self.row_base = self.row["fluid"]
        self.initial,self.stress = precondition(model,geo,stream) if pre else (
            self.row["fluid"].copy(),self.row["stress"].copy())
        close = next(r for r in json.loads((SCREEN/"closest_approaches.json").read_text())
                     if r["seed"]==seed and r["phase"]=="18")
        contact_pair = [g.pairs.index(tuple(a)) for a in close["closest"]["contacts"]]
        target, = np.flatnonzero((g.edge==sorted(contact_pair)).all(axis=1))
        self.target = int(target)
        self.pair = g.edge[target]
        self.receiver = int(self.pair[np.argmax(self.row_base[self.pair,0])])
        self.donor = int(self.pair[np.argmin(self.row_base[self.pair,0])])
        # Adapt the 1311 slit solver to the archived cap-angle screen geometry.
        fans = SimpleNamespace(i=g.edge[:,0],j=g.edge[:,1],x=g.xyz,normal=g.normals,
                               p=g.z[:,0],q=g.z[:,1],d=g.d[:,0],e=g.d[:,1],length=g.length,
                               hull_volume=g.dry_volume,radii=g.radius)
        shape = SimpleNamespace(CAP_HEIGHT=geo.CAP_HEIGHT,THETA=geo.THETA,WATER_FRACTION=geo.VUNIT_FRACTION)
        self.slit = neck.Slit(shape,fans,target,n)
        self.storage = SimpleNamespace(storage=True)
        self.zone_norm = float(trapezoid(self.slit.mode,self.slit.z))*DECAY
        self.projected_sq = (self.slit.z[None,:]-g.z[target,:,None])**2
        # The archived support term equals b - n*x. Recover the affine shell planes.
        path = SCREEN/f"checkpoint_{seed}.npz"
        with np.load(path) as rows:
            epoch = int(np.flatnonzero(rows["epochs"][:,0]==START)[0])
            self.outer = rows[f"{epoch:03d}:outer_normals"]
        self.offset = g.outer_base[0]+g.xyz[0]@self.outer.T

    def traction(self,v,pressure):
        # Virtual work of pressure over the wet disk on each adjacent face.
        radius = self.g.radius(v[self.pair])[:,None]
        reachable = radius**2>self.projected_sq
        half = np.sqrt(np.maximum(0.,radius**2-self.projected_sq))
        distance = self.g.d[self.target,:,None]
        lo, hi = np.maximum(0.,distance-half),distance+half
        transverse = DECAY*(np.exp(-lo/DECAY)-np.exp(-hi/DECAY))*reachable
        loaded_area = trapezoid(transverse*self.slit.mode,self.slit.z,axis=1)
        return float(np.dot(pressure[self.pair]-RESISTANCE,loaded_area)/(2*self.zone_norm))

    def pocket_state(self,owned,lift):
        free = owned.copy()
        free[self.pair],store = self.slit.reconstruct(free[self.pair],lift,self.storage)
        pressure = self.pressure(free,owned.sum())
        section = (self.slit.section(self.slit.lines(free[self.pair],lift),pressure[self.pair])
                   if store>0. or min(free[self.pair])>1e-14 else self.neck.Section())
        clearance = self.g.clearance(self.g.radius(free))
        pair_safe = float(clearance[self.pair].min()-lift/2)
        if section.width>0.:
            ends = self.slit.start+np.array(section.bounds)[:,None]*self.slit.direction
            pair_safe = min(pair_safe,float(np.min(self.offset-ends@self.outer.T)
                                           -(self.neck.LENGTH+section.max_gap+lift)/2))
        return free,store,pressure,section,clearance,pair_safe

    def pressure(self,free,total):
        film = self.model.FILM
        gamma = 45 * (.025 + film)**(4/3)
        local = .25+1.5*free + gamma*(1.+.22*self.row["rho"])*((free+film)**(-1/3)-film**(-1/3))
        return np.maximum(0.,local+30.*max(total-self.slack,0.))

    def pulse_peak(self):
        def gate(lift):
            _,_,_,s,_,_ = self.pocket_state(self.initial[:,0],lift)
            return min(s.width/screen.WIDTH,s.area/screen.AREA)-1.
        upper = .001
        while upper<.20:
            try:
                good = gate(upper)>=0.
            except self.neck.InfeasibleNeck:
                # Preserve a feasible lower bracket near the storage limit.
                lo,hi = 0.,upper
                for _ in range(60):
                    mid = (lo+hi)/2
                    try:
                        gate(mid)
                    except self.neck.InfeasibleNeck:
                        hi = mid
                    else:
                        lo = mid
                upper,good = lo,gate(lo)>=0.
                if not good:
                    break
            if good:
                onset = brentq(gate,0.,upper,xtol=2e-13) if gate(0.)<0. else 0.
                return 1.25*onset
            upper *= 1.4
        raise ValueError("A geometrically open, fillable pulse could not be initialized")


def flux(local,state,free,pressure,section,g_clearance,stress,dt):
    model = local.model
    g = local.g
    owned,salt,tag = state.T
    v,c = free, (salt+model.FILM)/(owned+model.FILM)
    a = np.divide(tag,owned,out=np.zeros_like(tag),where=owned>0.)
    active = (local.row["load"]>1.-.85*stress)|(v>=model.WET)
    area = g.areas*active
    gate = float(model.ref.smoothstep01((local.row["seal"]-model.ref.S_SEAL)/model.ref.DELTA_S_SEAL))
    head = .8*area/max(area.sum(),1e-15)*(c-1-pressure)
    inlet = np.maximum(head,0.)
    outlet = -np.minimum(head,0.)*v/(v+model.FILM)
    leak = (2.*np.clip(-g_clearance/.02,0.,1.) + 2.*g.rim*(1.-gate))*v
    pump = .18*np.minimum(area/np.median(g.areas),1.)*(1.-c+1.10*gate*local.row["supply"])
    i,j = g.edge.T
    dP = pressure[i]-pressure[j]
    up = np.where(dP>=0.,i,j)
    down = np.where(dP>=0.,j,i)
    _,_,mobility = g.apertures(v)
    mobility[local.target] = section.conductance
    flow_factor = abs(dP)*active[down]*v[up]/(v[up]+model.FILM)
    flow = (.08*model.ref.SLIT_CONDUCTANCE_SCALE*g.length/.1+mobility)*flow_factor
    discharge = np.bincount(up,flow,minlength=len(v))+outlet+leak
    fraction = np.minimum(1.,v/np.maximum(dt*discharge,1e-30))
    flow *= fraction[up]
    slit = float(mobility[local.target]*flow_factor[local.target]*fraction[up[local.target]])
    outlet *= fraction
    leak *= fraction
    net_bath = inlet-outlet-leak
    net_salt = pump-c*leak
    new_tag = slit*(1.-a[local.donor]) if up[local.target]==local.donor else 0.
    bath_tag = -a*(outlet+leak)
    source_tag = bath_tag.copy()
    source_tag[local.receiver] += new_tag

    def vector(edge_flow,external):
        return external + np.bincount(down,edge_flow,minlength=len(v)) - np.bincount(up,edge_flow,minlength=len(v))

    dv = vector(flow,net_bath)
    ds = vector(c[up]*flow,net_salt)
    da = vector(a[up]*flow,source_tag)
    delta = dt*np.column_stack((dv,ds,da))
    signed = slit if up[local.target]==local.donor else -slit
    external = dt*np.array([net_bath.sum(),net_salt.sum(),source_tag.sum()])
    return delta,external,signed,float(dt*new_tag),float(fraction[discharge>0].min(initial=1.))


def pulse_value(t,amplitude):
    age = t-START
    if age<=.25:
        return amplitude
    if age>=.30:
        return 0.
    z = (age-.25)/.05
    return amplitude*(1.-z*z*(3.-2.*z))


def trial(task):
    seed,setup,arm,dt,intervals = task
    model,geo,neck = references()
    model_geometry = Local(model,geo,neck,seed,setup,intervals)
    local = model_geometry
    n = len(local.g.pairs)
    state = np.column_stack((local.initial,np.zeros(n)))
    first = state.sum(axis=0)
    stress = local.stress.copy()
    compliance = {"fixed":0.,"press":.04,"stiff":.01,"pulse":0.}[arm]
    amplitude = local.pulse_peak() if arm=="pulse" else 0.
    lift = amplitude
    relax = -expm1(-dt/WALL_TIME)
    generation = []
    checkpoints = []
    budget = max_error = np.zeros(3)
    max_vol_recon = 0.
    min_limiter = 1.
    net = gross = tagged = 0.
    censor = None
    every = round(SAMPLE/dt)
    last = round((END-START)/dt)
    for step in range(last+1):
        t = START+step*dt
        if arm=="pulse":
            lift = pulse_value(t,amplitude)
        try:
            v,store,p,section,safe,pair_safe = local.pocket_state(state[:,0],lift)
        except neck.InfeasibleNeck as e:
            censor = dict(t=t,reason="neck_storage_exceeds_donor_inventory",**e.args[0])
            break
        crossing = bool(np.any((v>=model.WET) & (safe<=0.)))
        if crossing or (section.width>0. and pair_safe<=0.):
            censor = dict(t=t,reason="outer_boundary_clearance_failed",pair_clearance=pair_safe)
            break
        expected_store = neck.LENGTH*section.area/local.slit.volume_unit
        if abs(expected_store-store)>1e-10:
            raise ValueError(("Inconsistent geometric storage",t,expected_store,store))
        max_vol_recon = max(max_vol_recon,abs(v.sum()+store-state[:,0].sum()))
        force = local.traction(v,p)
        connection = bool(section.width>=screen.WIDTH and section.area>=screen.AREA
                          and min(v[local.pair])>=model.WET and pair_safe>=screen.CLEARANCE)
        generation.append((t,section.area,section.width,lift,connection,store,force,net,gross))
        if step%every==0:
            checkpoints.append(dict(t=t,area=section.area,width=section.width,lift=lift,open=connection,
                                    store=store,traction=force,pair_clearance=pair_safe,
                                    owner_pressure=p[local.pair].tolist(),receiver_water=float(v[local.receiver]),
                                    receiver_owned=float(state[local.receiver,0]),donor_water=float(v[local.donor]),
                                    receiver_tag=float(state[local.receiver,2]),
                                    donor_tag=float(state[local.donor,2]),whole_water=float(state[:,0].sum()),
                                    net=net,gross=gross,tagged=tagged))
        if step==last:
            break
        delta,source,q,added,limiter = flux(local,state,v,p,section,safe,stress,dt)
        state += delta
        min_limiter = min(min_limiter,limiter)
        if (not np.isfinite(state).all() or state[:,0].min() < -1e-12 or state[:,1].min() <= -model.FILM
                or state[:,2].min() < -1e-12 or (state[:,2]-state[:,0]).max()>1e-12):
            raise ValueError((seed,setup,arm,t,"invalid water, solute or target tag"))
        state[:,0] = np.maximum(0.,state[:,0])
        state[:,2] = np.maximum(0.,state[:,2])
        budget = budget+source
        max_error = np.maximum(max_error,abs(state.sum(axis=0)-first-budget))
        stress += -expm1(-dt/.8)*(1-local.row["supply"]-stress)
        net += dt*q
        gross += dt*abs(q)
        tagged += added
        if arm!="pulse":
            lift += relax*(max(0.,compliance*force)-lift)
    raw = np.array(generation)
    if len(raw)==0 or max(max_error)>1e-8:
        raise ValueError(("Unusable trajectory",seed,setup,arm,censor,max_error))
    valid = np.flatnonzero(raw[:,4])
    open_time = float(raw[valid[0],0]) if len(valid) else None
    last_open = float(raw[valid[-1],0]) if len(valid) else None
    resolved_flow = sum(np.abs(np.diff(raw[:,7]))[raw[:-1,4].astype(bool)])
    result = dict(seed=seed,setup=setup,arm=arm,dt=dt,intervals=intervals,
                  target=[local.g.pairs[i] for i in local.pair],receiver=local.g.pairs[local.receiver],
                  donor=local.g.pairs[local.donor],initial_water=local.initial[local.pair,0].tolist(),
                  max_pressure_force=float(raw[:,6].max()), max_area=float(raw[:,1].max()),
                  max_width=float(raw[:,2].max()), max_lift=float(raw[:,3].max()),
                  first=open_time,last=last_open,dwell=neck.longest_streak(raw[:,4].astype(bool),dt),
                  last_geometric=float(raw[raw[:,1]>0.,0][-1]) if np.any(raw[:,1]>0.) else None,
                  peak_storage=float(raw[:,5].max()),net=float(net),gross=float(gross),resolved_gross=float(resolved_flow),
                  pulse_peak=amplitude,censor=censor,completed=censor is None,tag_ever=tagged,
                  budget=max_error.tolist(),storage_budget=max_vol_recon,limiter=min_limiter,checkpoints=checkpoints)
    return result


def case_file(case):
    h,where,arm,dt,n = case
    return HERE/"branches"/f"{h}-{where}-{arm}-{dt:g}-{n}.json"


def execute(case):
    row = trial(case)
    screen.save(case_file(case),row)
    print(case,"open",row["first"],row["last"],"net",row["net"],"dwell",row["dwell"],
          "censor",row["censor"],flush=True)
    return row


def at_or_after(rows,t):
    return next((r for r in rows if r["t"]>=t-1e-9),None)


def assess(row,fixed):
    entry = dict(seed=row["seed"], setup=row["setup"],arm=row["arm"],dt=row["dt"],
                 first=row["first"],last=row["last"],dwell=row["dwell"],max_lift=row["max_lift"],
                 max_area=row["max_area"],gross_open=row["resolved_gross"],gross=row["gross"],net=row["net"],
                 censor=row["censor"],press_pass=False,completed=row["completed"],peak_store=row["peak_storage"])
    target = row["last"]
    if target is not None:
        for post in (1.,3.):
            obs = at_or_after(row["checkpoints"],target+post)
            base = at_or_after(fixed["checkpoints"],target+post)
            entry[f"post_{post:g}"] = (dict(t=obs["t"],receiver_tag=obs["receiver_tag"],
                                          receiver_delta=obs["receiver_water"]-base["receiver_water"])
                                     if obs is not None and base is not None else None)
    post = entry.get("post_3")
    passes = (row["completed"] and row["dwell"]>=.25-1e-9 and row["resolved_gross"]>=1e-5
              and bool(post) and post["receiver_tag"]>=1e-5 and post["receiver_delta"]>=1e-5)
    entry["press_pass"] = bool(passes and row["arm"] in ("press","stiff"))
    entry["terminal_tag"] = row["checkpoints"][-1]["receiver_tag"]
    return entry


def main():
    if hashlib.sha256((HERE/"protocol.md").read_bytes()).hexdigest()!=LOCK:
        raise ValueError("Protocol changed")
    (HERE/"branches").mkdir(exist_ok=True)
    specs = {"tight":("fixed","press","pulse","stiff"),
             "native":("fixed","press","pulse","stiff"),
             "preconditioned":("fixed","press","pulse")}
    jobs = [(1314,s,arm,dt,n) for s,arms in specs.items() for arm in arms for dt,n in LEVELS]
    results = {}
    with ProcessPoolExecutor(max_workers=6) as pool:
        tasks = {pool.submit(execute,c):c for c in jobs}
        for f in as_completed(tasks):
            results[tasks[f]] = f.result()
    scored = []
    for c,row in results.items():
        h,s,_,dt,n = c
        scored.append(assess(row,results[h,s,"fixed",dt,n]))
    selected = [(s,arm) for s,arms in specs.items() for arm in arms if arm in ("press","stiff") and all(
        r["press_pass"] for r in scored if r["setup"]==s and r["arm"]==arm)]
    if selected:
        s,arm = selected[0]
        added = [(1315,s,a,dt,n) for a in ("fixed","pulse",arm) for dt,n in LEVELS]
        with ProcessPoolExecutor(max_workers=6) as pool:
            for c,row in zip(added,pool.map(execute,added)):
                results[c] = row
        for c in added:
            h,s,_,dt,n = c
            scored.append(assess(results[c],results[h,s,"fixed",dt,n]))
    screen.save(HERE/"summary.json",dict(cases=len(results),selected=selected,readouts=sorted(
        scored,key=lambda r:(r["seed"],r["setup"],r["arm"],r["dt"])),
        budget_error=max(max(r["budget"]) for r in results.values()),
        store_error=max(r["storage_budget"] for r in results.values())))


if __name__=="__main__":
    main()
