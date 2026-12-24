"""Mutation testing for coloured-formation-v1 (runner and independent scorer) against tests/test_coloured_formation.py.
The 108-second bitwise replay of noise-gain-settled B is deselected here; replay mutants are caught by test_replay_detects_changes."""
import os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
R='benchmarks/stage_response/coloured_formation.py'; C='archive/study-launches/2026-11-26-coloured-formation/design/score_coloured_formation.py'
L=[
(R,"SEED, PILOT_SEED = 20261217, 20261216","SEED, PILOT_SEED = 20261215, 20261216"),(R,"WHITE_OMEGAS = (12.5, 25,","WHITE_OMEGAS = (25,"),(R,"COLOURED_OMEGAS = (25, 50, 100, 200, 400)","COLOURED_OMEGAS = (25, 50, 100, 200)"),
(R,"CVS = (0., .10)","CVS = (0., .20)"),(R,"TAU_ARM = (1.0, 5.0)","TAU_ARM = (1.0, 4.0)"),(R,"REPLAY_TASK, REPLAY_SEED, REPLAY_HISTORIES = ('none', 100, .10), NS.SEEDS['B']","REPLAY_TASK, REPLAY_SEED, REPLAY_HISTORIES = ('none', 100, .10), NS.SEEDS['A']"),
(R,"KAPPA_OMEGAS = (100, 200, 400)","KAPPA_OMEGAS = (50, 100, 200)"),(R,"LIMITS = dict(M.LIMITS, null_share","LIMITS = dict(M.LIMITS, projection_hit_fraction=.10, null_share"),(R,"null_share=.08","null_share=.10"),
(R,"eta_variance=.02","eta_variance=.03"),(R,"eta_autocorrelation=.02","eta_autocorrelation=.03"),(R,"kappa_range=(1.5, 8.)","kappa_range=(1.5, 10.)"),(R,"kappa_lin_factor=1.5","kappa_lin_factor=2."),
(R,"both_100=.75","both_100=.70"),(R,"both_400=.25","both_400=.20"),(R,"kappa_agree=2.","kappa_agree=3."),(R,"both_calibrated=.75","both_calibrated=.70"),(R,"F3=.45","F3=.50"),
(R,"LF.ETA_EVERY, 600","LF.ETA_EVERY, 60"),
(R,"return w+col+[('none', 200, .10, 'coloured', t) for t in TAU_ARM]","return w+col"),(R,"return math.sqrt((1+tau)/(2*tau))","return math.sqrt(1/(2*tau))"),
(R,"return (1+tau)/(1+abs(rate)*tau)","return (1+tau)/(1+rate*tau)"),(R,"np.linalg.eigvals(H.numjac(f, z['state'])).real.max()","np.linalg.eigvals(H.numjac(f, z['state'])).real.min()"),
(R,"a = LF.ou_factor(H.FINE, tau); b = math.sqrt(1-a*a); c = c_match(tau)\n    with","a = LF.ou_factor(H.FINE, TAU_C); b = math.sqrt(1-a*a); c = c_match(tau)\n    with"),
(R,"fine, coarse, eta, used = LF.coloured_inputs(eta, z, a, b, c)\n                    for","fine, coarse, eta, used = LF.coloured_inputs(eta, z, a, b)\n                    for"),
(R,"lev[1].step(u+(k-1)*H.FINE, 'abrupt', coarse[k//2], mask)","lev[1].step(u+(k-1)*H.FINE, 'abrupt', fine[k], mask)"),
(R,"mask = np.full(n, u < noise_units)","mask = np.full(n, u <= noise_units)"),(R,"acc = LF.EtaStats(round(tau/(ETA_EVERY*H.FINE))) if coloured","acc = LF.EtaStats(round(TAU_C/(ETA_EVERY*H.FINE))) if coloured"),
(R,"if coloured and z is not None:","if z is not None:"),(R,"(z[k-1]+z[k])/np.sqrt(2.)","z[k]"),(R,"gens = [[np.random.default_rng([seed, 7, h, cc]) for cc in range(H.N0)] for h in histories]\n        eta","gens = [[np.random.default_rng([seed, 8, h, cc]) for cc in range(H.N0)] for h in histories]\n        eta"),
(R,"lev[li].x.reshape(n, -1), lev[li].F[:, None]], axis=1)\n            if u >= noise_units:","lev[0].x.reshape(n, -1), lev[li].F[:, None]], axis=1)\n            if u >= noise_units:"),
(R,"(acc.result(tau) if acc is not None and acc.c2 else None)","(acc.result(TAU_C) if acc is not None and acc.c2 else None)"),
(R,"lv['hit_fraction'] *= NS.rebase(total_units); lv['projection_rate'] *= NS.rebase(total_units)","lv['projection_rate'] *= NS.rebase(total_units)"),
(R,"noise, TAU_C if tau is None else tau, capture=True)","noise, TAU_C, capture=True)"),
(R,"if u+1 == window:","if u == window:"),(R,"gens = [[np.random.default_rng([seed, 7, h, cc]) for cc in range(H.N0)] for h in histories]\n    eta","gens = [[np.random.default_rng([seed, 9, h, cc]) for cc in range(H.N0)] for h in histories]\n    eta"),
(R,"classes=bool(np.array_equal(cls, old['cls']))","classes=True"),(R,"levels=bool(np.array_equal(GN, old['GN']))","levels=True"),
(R,"    if not ((d >= 0).all() or (d <= 0).all()):\n        return dict(status='undefined', value=None)\n    up","    up"),
(R,"((y_c == lo) and y.count(lo) > 1) or ","") ,(R,"weak = (y_c >= hi) if up else (y_c <= lo)","weak = (y_c >= hi)"),(R,"bound=('<=', omega_c/om[-1]) if weak else ('>=', omega_c/om[0])","bound=('<=', omega_c/om[-1]) if weak else ('>=', omega_c/om[1])"),
(R,"lw = math.log(om[i])+(y_c-a)/(b-a)*(math.log(om[i+1])-math.log(om[i]))","lw = math.log(om[i])+(y_c-a)/(b-a)*(om[i+1]-om[i])/om[i]"),(R,"return dict(status='ok', value=omega_c/math.exp(lw)","return dict(status='ok', value=math.exp(lw)/omega_c"),
(R,"len(set(y)) < 2:\n        return dict","len(set(y)) < 1:\n        return dict"),
(R,"best = omega_c/(om[i]**(1-t)*om[i+1]**t); break","best = omega_c/(om[i]**t*om[i+1]**(1-t)); break"),
(R,"return float(math.exp(sum(math.log(x) for x in v)/len(v))) if len(v) >= need else None","return float(sum(v)/len(v)) if len(v) >= need else None"),(R,"if len(v) >= need else None","if len(v) >= 1 else None"),
(R,"lad = {o: D[(k, o, .10, 'white', None)]['S'] for o in WHITE_OMEGAS}\n        out['S'][k] = {o: kappa_hat(o, D[(k, o, .10, 'coloured', TAU_C)]['S'], lad)","lad = {o: D[(k, o, .10, 'white', None)]['S'] for o in WHITE_OMEGAS}\n        out['S'][k] = {o: kappa_hat(o, D[(k, o, 0., 'coloured', TAU_C)]['S'], lad)"),
(R,"out['both']['none'] = {o: kappa_hat(o, D[('none', o, 0., 'coloured', TAU_C)]['both'], lad)","out['both']['none'] = {o: kappa_hat(o, D[('none', o, .10, 'coloured', TAU_C)]['both'], lad)"),
(R,"out['tau'] = {tau: kappa_hat(200, D[('none', 200, .10, 'coloured', tau)]['S'], lad)","out['tau'] = {tau: kappa_hat(100, D[('none', 200, .10, 'coloured', tau)]['S'], lad)"),
(R,"for o in KAPPA_OMEGAS], 2) for k in KINETICS}","for o in KAPPA_OMEGAS], 3) for k in KINETICS}"),(R,"for o in KAPPA_OMEGAS], 1)\n","for o in COLOURED_OMEGAS], 1)\n"),
(R,"for o in KAPPA_OMEGAS) for k in KINETICS) >= 2\n    F2","for o in KAPPA_OMEGAS) for k in KINETICS) >= 3\n    F2"),(R,"lo <= ks[k] <= hi for k in KINETICS) >= 2","lo <= ks[k] <= hi for k in KINETICS) >= 1"),
(R,"klin[k]/f <= ks[k] <= klin[k]*f for k","klin[k]/f <= ks[k] for k"),(R,"ks['kin2x0.5'] < ks['none'] and ks['kin2x0.5'] < ks['vsn1x2']","ks['kin2x0.5'] < ks['none'] or ks['kin2x0.5'] < ks['vsn1x2']"),
(R,"1/L['kappa_agree'] <= ks['none']/K['kappa_both'] <= L['kappa_agree']","ks['none']/K['kappa_both'] <= L['kappa_agree']"),(R,"for k in KINETICS for o in (25, 50))","for k in KINETICS for o in (25,))"),
(R,"zip(COLOURED_OMEGAS, COLOURED_OMEGAS[1:])) for k in KINETICS)","zip(COLOURED_OMEGAS, COLOURED_OMEGAS[1:])) for k in KINETICS[:2])"),(R,"tv[0] < tv[1] < tv[2]","tv[0] < tv[2]"),
(R,"F5=both('none', 100, 0.) >= L['both_100']","F5=both('none', 100, .10) >= L['both_100']"),(R,"F6=both('none', 400, 0.) >= L['both_400']","F6=both('none', 400, 0.) > L['both_400']"),
(R,"(forecasts[k]-float(outcomes[k]))**2","abs(forecasts[k]-float(outcomes[k]))"),
(R,"projection_hits=bool(white) and max(v['hit_fraction'] for v in white) <= L","projection_hits=bool(lv) and max(v['hit_fraction'] for v in lv) <= L"),
(R,"abs(e['full']['variance']-1) <= L['eta_variance']","abs(e['window']['variance']-1) <= L['eta_variance']"),(R,"abs(e['full']['autocorrelation']-e['full']['expected']) <= L['eta_autocorrelation']","True"),
(R,"r['task'][4] in by_tau and r['eta'] == by_tau[r['task'][4]]","r['task'][4] in by_tau"),(R,"g['null_share'] = all(s is None or abs(s) <= L['null_share']","g['null_share'] = all(s is None or s <= L['null_share']"),
(R,"and rep is not None and sorted(e['tau'] for e in etas) == sorted(TAUS))","and rep is not None)"),(R,"and len(refs) == len(Q.REFERENCES) and rep","and rep"),
(R,"all(len(r['histories']) == HISTORIES for r in rows)","True"),(R,"        g['replay_identity'] = all(rep.values())","        g['replay_identity'] = True"),
(R,"g.update({k: bool(x) for k, x in rg.items()})","pass"),(R,"g['no_failed_job'] = not failures","g['no_failed_job'] = True"),(R,"bool((G == G[:, :1]).all()) and","True and"),
(R,"(x is None or abs(x-y) <= 1e-9*max(1., abs(x))) for x, y in zip(kv, kl))","True for x, y in zip(kv, kl))"),
(R,"it, itc = items(D[0], K[0], klin), items(D[1], K[1], klin)","it, itc = items(D[1], K[1], klin), items(D[1], K[1], klin)"),
(C,"KLIN = {'none': 2.704, 'kin2x0.5': 1.562, 'vsn1x2': 2.924}","KLIN = {'none': 2.704, 'kin2x0.5': 2.5, 'vsn1x2': 2.924}"),(C,"ssb += cells; sse += tot-cells-reps","ssb += cells; sse += tot-cells"),
(C,"return (msb-mse)/den if den > 1e-12 else None","return msb/den if den > 1e-12 else None"),(C,"(e == 0).sum() >= 2 and (e == 1).sum() >= 2","(e == 0).sum() >= 1 and (e == 1).sum() >= 1"),
(C,"return oc/min(sols) if sols else None","return oc/max(sols) if sols else None"),(C,"(yc == min(y) and y.count(min(y)) > 1) or ","") ,(C,"e = f['cls'][0][-1]","e = f['cls'][1][-1]"),
(C,"F2=sum(kS[k] is not None and 1.5 <= kS[k] <= 8. for k in KIN) >= 2","F2=sum(kS[k] is not None and 1.5 <= kS[k] for k in KIN) >= 2"),(C,"agree=it == res['items']","agree=True"),
(C,"F10=None not in kt and kt[0] < kt[1] < kt[2]","F10=None not in kt and kt[0] < kt[2]"),(C,"F8=min(Bc(k, o, .10) for k in KIN for o in (25, 50)) >= .75","F8=min(Bc(k, o, .10) for k in KIN for o in (25,)) >= .75"),
(C,"for o in SUMMARY], 2)","for o in SUMMARY], 1)"),(C,"(FORECAST[k]-float(it[k]))**2","abs(FORECAST[k]-float(it[k]))"),(C,"if not res.get('qualified'):","if False:"),
]
SP=os.path.dirname(os.path.abspath(__file__))
def run(i, t):
    d=tempfile.mkdtemp(dir=SP); env=dict(os.environ, PYTHONPATH=f'{SP}:.', PYTHONPYCACHEPREFIX=d+'/pyc', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', CUDA_VISIBLE_DEVICES='')
    if t:
        src=open(t[0]).read(); n=src.count(t[1])
        if n<1: return 'NOMATCH', t
        open(d+'/m.py','w').write(src.replace(t[1], t[2], 1)); env.update(MUT_TARGET=os.path.basename(t[0]), MUT_FILE=d+'/m.py')
    r=subprocess.run(['nice','-n','19',sys.executable,'-m','pytest','-x','-q','-p','mutplug','-p','no:cacheprovider','-k','not replay_one_history','tests/test_coloured_formation.py'],env=env,capture_output=True,text=True)
    return ('pass' if r.returncode==0 else 'caught'), t
if __name__=='__main__':
    print('baseline', run(-1,None)[0], flush=True)
    with ThreadPoolExecutor(int(os.environ.get('MUT_WORKERS', '4'))) as ex: R_=list(ex.map(lambda q: run(*q), enumerate(L)))
    print(len(L), {k: sum(a==k for a,_ in R_) for k in ('caught','pass','NOMATCH')})
    for a,t in R_:
        if a!='caught': print(a, t)
