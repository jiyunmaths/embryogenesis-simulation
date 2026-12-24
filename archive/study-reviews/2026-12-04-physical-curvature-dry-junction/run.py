"""Estimate dimensional curvature and test dry-junction hydraulic continuity."""
from dataclasses import dataclass
import hashlib
import importlib.util
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

HERE=Path(__file__).resolve().parent
ARCHIVE=HERE.parent
SEED=1314
AGENDA=(18.,24.)
RADIUS=40.
TENSION=.5
ANGLE=35.
PRESSURE_UNIT=50.
VISCOSITY=.001
T_PER_UNIT=400.
GAPS=(20.,50.,100.)
LOADS=(1.,10.,50.)
CAPTURE=.005
FILM=.025
WF=.01


def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    obj=importlib.util.module_from_spec(spec)
    sys.modules[name]=obj
    spec.loader.exec_module(obj)
    return obj


def film_reference():
    path=ARCHIVE/"2026-12-04-live-contact-films"/"run.py"
    expected="a20ad480b1eed7fc9cdc460169fa8ec43caea607596030ec06ab597c28b89ec4"
    if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
        raise ValueError("Pinned contact-strip geometry source changed")
    return load("film_geometry",path)


def cap_coeff(angle):
    slope=np.tan(np.deg2rad(angle)/2)
    return np.pi*slope*(3.+slope*slope)/3.


def water_unit(radius):
    return WF*4.*np.pi*radius**3/3.


def cap(v,radius=RADIUS,tension=TENSION,angle=ANGLE):
    # gamma in mN/m and radii in micrometres yield pressure in Pa.
    footprint=np.cbrt(np.asarray(v)*water_unit(radius)/cap_coeff(angle))
    spherical=footprint/np.sin(np.deg2rad(angle))
    pressure=np.divide(2.*tension*1000.,spherical,out=np.full_like(spherical,np.inf),where=spherical>0.)
    return footprint,spherical,pressure


def coefficient(radius,tension,angle=ANGLE):
    return 2.*1000.*tension*np.sin(np.deg2rad(angle))*np.cbrt(cap_coeff(angle)/water_unit(radius))/PRESSURE_UNIT


def quantiles(a):
    return np.quantile(a,[0,.25,.5,.75,1.]).tolist()


def calibration(t,volume,wet):
    occupied=volume[wet]
    footprint,spherical,p=cap(occupied)
    gamma=45*(.025+FILM)**(4/3)
    geometry_ref=np.array([cap(occupied,radius,tension)[2]
                           for radius,tension in product((35.,45.),(.2,.8))])
    native_p=PRESSURE_UNIT*gamma*(occupied+FILM)**(-1./3)
    return dict(t=t,n=len(occupied),volume_model=quantiles(occupied),
                aperture_radius_um=quantiles(footprint),curvature_radius_um=quantiles(spherical),
                geometric_curvature_um_inverse=quantiles(2./spherical),central_laplace_pa=quantiles(p),
                low_high_full_pressure_span_pa=[float(geometry_ref.min()),float(geometry_ref.max())],
                nominal_regularized_unshifted_pa=quantiles(native_p),
                fourfold_regularized_unshifted_pa=quantiles(4.*native_p),
                nominal_A=gamma,physical_central_A=coefficient(RADIUS,TENSION),
                nominal_equivalent_gamma=gamma/coefficient(RADIUS,1.),
                nominal_equivalent_gamma_radius_range=[gamma/coefficient(rad,1.) for rad in (35.,45.)],
                physical_A_bracket=[coefficient(45.,.2),coefficient(35.,.8)])


def dry_path(g,length,breadth,margin,wet,largest,scale,volume):
    # The lower-volume terminal is the upstream reservoir at equal tension.
    eligible=(~wet).copy()
    eligible[largest]=True
    inside=(margin>=.01)&eligible[g.edge].all(axis=1)
    inside &= ~np.isin(g.edge,largest).all(axis=1)
    a,b=g.edge[inside].T
    cost=length[inside]/breadth[inside]
    mat=coo_matrix((cost,(a,b)),shape=(len(wet),len(wet))).tocsr()
    distance,pred=dijkstra(mat+mat.T,directed=False,indices=int(largest[0]),return_predecessors=True)
    node=int(largest[1])
    if not np.isfinite(distance[node]):
        return None
    chain=[node]
    while node!=largest[0]:
        node=int(pred[node])
        chain.append(node)
    chain.reverse()
    assert len(chain)>=3 and not wet[chain[1:-1]].any()
    index={tuple(sorted(e)):i for i,e in enumerate(g.edge)}
    edges=[index[tuple(sorted((a,b)))] for a,b in zip(chain,chain[1:])]
    return dict(contacts=[g.pairs[k] for k in chain],length_um=(scale*length[edges]).tolist(),
                width_um=(scale*breadth[edges]).tolist(),resistance_aspect_sum=float(distance[largest[1]]),
                intermediate_bulk_water_model=volume[chain[1:-1]].tolist())


@dataclass
class Junction:
    side_ratios: np.ndarray
    central_length: float
    width: float
    p_left: float
    p_right: float

    @classmethod
    def from_route(cls,route,p_left,p_right):
        lengths=np.array(route["length_um"])
        widths=np.array(route["width_um"])
        j=len(lengths)//2
        centre=(lengths[j-1]+lengths[j])/2
        thin=min(widths[j-1:j+1])
        sides=np.array([sum(lengths[:j-1]/widths[:j-1])+.5*lengths[j-1]/widths[j-1],
                        sum(lengths[j+1:]/widths[j+1:])+.5*lengths[j]/widths[j]])
        return cls(sides,centre,thin,p_left,p_right)

    @property
    def area(self):
        return self.width*self.central_length

    def port_conductance(self,h,h0):
        outside=12.*VISCOSITY*self.side_ratios/h0**3
        inside=6.*VISCOSITY*self.central_length/(self.width*h**3)
        return 1./(outside+inside)

    def equilibrium(self,h,h0):
        a,b=self.port_conductance(h,h0)
        return (a*self.p_left+b*self.p_right)/(a+b)


def fixed(j,h,duration):
    a,b=j.port_conductance(h,h)
    q=(j.p_left-j.p_right)/(1./a+1./b)
    initial=j.area*h
    donor=q*duration
    receiver_tag=donor+initial*np.expm1(-donor/initial)
    return dict(mode="supported",gap_nm=1000*h,remaining_gap_nm=1000*h,end_s=duration,
                final_flow_pl_per_min=float(q*.06),tagged_to_receiver_pl=float(receiver_tag/1000.),
                receiver_gain_pl=float(donor/1000.),donor_gain_pl=float(-donor/1000.),
                film_volume_initial_pl=float(initial/1000.),film_volume_final_pl=float(initial/1000.),
                mass_error_pl=0.,captured=False,positive_donor_at_start=bool(q>0.),through_duration_s=duration if q>0. else 0.)


def relax(j,h0,load,duration,solver):
    holding=j.equilibrium(h0,h0)+load
    initial=j.area*h0

    def rates(t,state):
        h,c,_,_,_=state
        h=max(h,CAPTURE*.5)
        a,b=j.port_conductance(h,h0)
        left=a*(j.p_left-holding)
        right=b*(holding-j.p_right)
        tagged_out=(max(right,0.)+max(-left,0.))*np.clip(c,0.,1.)
        c_rate=(max(left,0.)-tagged_out-c*(left-right))/(j.area*h)
        return [(left-right)/j.area,c_rate,max(right,0.)*np.clip(c,0.,1.),-left,right]

    def capture(_,state):
        return state[0]-CAPTURE
    capture.terminal=True
    capture.direction=-1

    def below20(_,state):
        return state[0]-.020
    below20.terminal=False
    below20.direction=-1

    sol=solve_ivp(rates,(0.,duration),[h0,0.,0.,0.,0.],method=solver,rtol=5e-10,atol=1e-11,
                  events=(capture,below20),max_step=duration/50.)
    if not sol.success:
        raise RuntimeError(sol.message)
    gap,c,tag,from_left,to_right=sol.y[:,-1]
    assert 0.<=c<=1.+1e-9
    assert tag>=-1e-12 and tag<=max(to_right,0.)+1e-9
    trapped=j.area*gap
    budget=from_left+to_right+trapped-initial
    stopped=bool(sol.t_events[0].size)
    assert abs(budget)<1e-8
    return dict(mode="relaxing",gap_nm=1000*h0,load_pa=load,holding_pressure_pa=float(holding),
                remaining_gap_nm=float(1000*gap),end_s=float(sol.t[-1]),captured=stopped,
                below_20_nm_s=float(sol.t_events[1][0]) if sol.t_events[1].size else (0. if h0<=.020 else None),
                positive_donor_at_start=bool(j.p_left>holding),
                through_duration_s=float(sol.t[-1]) if j.p_left>holding else 0.,
                final_flow_pl_per_min=0. if stopped else float(rates(sol.t[-1],sol.y[:,-1])[-1]*.06),
                tagged_to_receiver_pl=float(tag/1000.),film_volume_initial_pl=float(initial/1000.),
                film_volume_final_pl=float(trapped/1000.),receiver_gain_pl=float(to_right/1000.),
                donor_gain_pl=float(from_left/1000.),mass_error_pl=float(abs(budget)/1000.))


def audit_closure(j,h,duration):
    # For a symmetric isolated parallel-film outlet, constant excess load
    # gives the analytic squeeze-film h^-2 law until physical capture.
    probe=Junction(np.zeros(2),j.central_length,j.width,90.,60.)
    load=.25
    dt=1.
    row=relax(probe,h,load,dt,"DOP853")
    expected=(h**(-2)+2.*load*dt/(3.*VISCOSITY*probe.central_length**2))**(-.5)
    np.testing.assert_allclose(row["remaining_gap_nm"],1000.*expected,atol=1e-8,rtol=0.)
    assert not row["captured"]
    same=fixed(Junction(j.side_ratios,j.central_length,j.width,45.,45.),h,duration)
    assert same["tagged_to_receiver_pl"]==same["final_flow_pl_per_min"]==0.
    return abs(row["remaining_gap_nm"]-1000.*expected)


def main():
    film=film_reference()
    _,local,model,geo,_=film.base.load()
    local.screen.params(model,geo,ANGLE,.8)
    inputs=local.screen.snapshots(geo,SEED)
    cal,paths,results,checks=[],[],[],[]
    with np.load(local.SCREEN/f"checkpoint_{SEED}.npz") as archived:
        for t in AGENDA:
            item=next(s for s in inputs if s["t"]==t)
            g=item["g"]
            k=int(np.flatnonzero(archived["epochs"][:,0]==t)[0])
            normals=archived[f"{k:03d}:outer_normals"]
            offsets=g.outer_base[0]+g.xyz[0]@normals.T
            v=item["fluid"][:,0]
            scale=RADIUS/(np.cbrt(3.*g.dry_volume/(4.*np.pi))/geo.R0)
            length,breadth,margin=film.geometry(g,normals,offsets,.1/scale)
            wet=v>=geo.WET
            cal.append(calibration(t,v,wet))
            inner=wet&(g.clearance(cap(v)[0]/scale)>=.01)
            terminals=np.flatnonzero(inner)
            chosen=terminals[np.argsort(v[terminals],kind="stable")[-2:]]
            route=dry_path(g,length,breadth,margin,wet,chosen,scale,v)
            if route is None:
                paths.append(dict(t=t,terminals=[g.pairs[i] for i in chosen],full_contact_dry_path=False))
                continue
            _,r,p=cap(v[chosen])
            demand=max(0.,.8*v.sum()-v[chosen[-1]])*water_unit(RADIUS)/1000.
            time=(31.-t)*T_PER_UNIT
            j=Junction.from_route(route,p[0],p[1])
            hneed=.1*np.cbrt(demand/max(fixed(j,.1,time)["receiver_gain_pl"],1e-30))
            target_tagged=brentq(lambda h:fixed(j,h,time)["tagged_to_receiver_pl"]-demand,.005,2.)
            holding_limit=brentq(lambda load:relax(j,.1,load,time,"DOP853")["remaining_gap_nm"]-20.,0.,1.,
                                 xtol=1e-9)
            need_bracket=[1000*hneed*((rad/RADIUS)**4*TENSION/gamma)**(1/3)
                          for rad,gamma in ((35.,.8),(45.,.2))]
            paths.append(dict(route,t=t,full_contact_dry_path=True,endpoint_radii_um=r.tolist(),endpoint_pressures_pa=p.tolist(),
                      differential_pa=float(p[0]-p[1]),equivalent_uniform_gap_nm_to_meet_demand=float(1000*hneed),
                      minimum_gap_for_tagged_demand_nm=float(1000*target_tagged),untraced_gap_bracket_nm=need_bracket,
                      largest_excess_load_to_retain_20_nm_pa=holding_limit,
                      target_redistribution_pl=float(demand),horizon_s=time,central_length_um=j.central_length,
                      central_width_um=j.width,um_per_envelope_radius=float(scale),
                      pressure_sign_reversal_tension_ratio=float(r[0]/r[1])))
            results.append(dict(t=t,mode="sealed",tagged_to_receiver_pl=0.,receiver_gain_pl=0.,gap_nm=0.,
                                remaining_gap_nm=0.,final_flow_pl_per_min=0.,end_s=time,mass_error_pl=0.,through_duration_s=0.))
            checks.append(dict(t=t,squeeze_formula_gap_error_nm=float(audit_closure(j,.05,time))))
            for gap in GAPS:
                h=gap/1000.
                results.append(dict(fixed(j,h,time),t=t))
                for load in LOADS:
                    a=relax(j,h,load,time,"DOP853")
                    b=relax(j,h,load,time,"Radau")
                    assert a["captured"]==b["captured"]
                    np.testing.assert_allclose([a["tagged_to_receiver_pl"],a["remaining_gap_nm"],a["end_s"]],
                                               [b["tagged_to_receiver_pl"],b["remaining_gap_nm"],b["end_s"]],
                                               rtol=1e-6,atol=1e-8)
                    checks.append(dict(t=t,gap_nm=gap,load_pa=load,solver_gap_difference_nm=
                                       abs(a["remaining_gap_nm"]-b["remaining_gap_nm"]),
                                       solver_tag_difference_pl=abs(a["tagged_to_receiver_pl"]-b["tagged_to_receiver_pl"])))
                    results.append(dict(a,t=t))
    out=dict(curvature=cal,paths=paths,junction_tests=results,checks=checks)
    (HERE/"results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(*cal,*paths,sep="\n")


if __name__=="__main__":
    main()
