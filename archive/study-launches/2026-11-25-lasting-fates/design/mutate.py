"""Mutation testing for lasting-fates-v1 (runner and independent scorer) against tests/test_lasting_fates.py."""
import os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
R='benchmarks/stage_response/lasting_fates.py'; C='archive/study-launches/2026-11-25-lasting-fates/design/score_lasting_fates.py'
L=[(R,"SEED, PILOT_SEED = 20261215","SEED, PILOT_SEED = 20261210"),(R,"OMEGAS = (25, 50, 100)","OMEGAS = (25, 100, 400)"),(R,"CVS = (0., .15, .30)","CVS = (0., .10, .20)"),
(R,"COLOURED = tuple((k, 25, .15)","COLOURED = tuple((k, 50, .15)"),(R,"TOTAL = 600","TOTAL = 300"),(R,"WINDOW = (200, 600)","WINDOW = (100, 600)"),(R,"LAG = 58","LAG = 57"),
(R,"TAU_C = 4.72/2.1","TAU_C = 2.1/4.72"),(R,"math.sqrt((1+TAU_C)/(2*TAU_C))","math.sqrt(1/(2*TAU_C))"),(R,"projection_hit_fraction=.10","projection_hit_fraction=.20"),
(R,"eta_variance=.02","eta_variance=.05"),(R,"eta_autocorrelation=.02","eta_autocorrelation=.1"),(R,"P24=.99, K400","P24=.98, K400"),(R,"K400=.90","K400=.80"),(R,"dN=.05","dN=.10"),
(R,"P24_all=.98","P24_all=.95"),(R,"colour_factor=2.","colour_factor=1.5"),(R,"colour_min=3","colour_min=2"),(R,"L1=.93","L1=.90"),
(R,"for c in CVS]+[(k, o, c, 'coloured')","for c in CVS[:2]]+[(k, o, c, 'coloured')"),(R,"return math.exp(-dt/tau)","return math.exp(-dt*tau)"),
(R,"b = math.sqrt(1-a*a)","b = 1-a"),(R,"np.random.default_rng([seed, 7, h, c])","np.random.default_rng([seed, 8, h, c])"),(R,"np.random.default_rng([seed, 9, h, c])","np.random.default_rng([seed, 7, h, c])"),
(R,"fine = c*math.sqrt(dt)*used","fine = math.sqrt(dt)*used"),(R,"used[k] = e; e = a*e+b*z[k]","used[k] = e; e = a*e+b*z[k-1]"),
(R,"(used[0::2]+used[1::2])/2.","used[1::2]"),(R,"for e in used[::ETA_EVERY]:","for e in used[::ETA_EVERY*2]:"),(R,"coarse[k//2] if coloured","fine[k] if coloured"),(R,"(z[k-1]+z[k])/np.sqrt(2.)","z[k]"),
(R,"if (k+1) % M.SAMPLE_EVERY == 0:","if k % M.SAMPLE_EVERY == 0:"),(R,"GN[li, u+1] = lev[li].x[..., :2]","GN[li, u+1] = lev[0].x[..., :2]"),
(R,"self.sp += float((e*old).sum())","self.sp += float((e*e).sum())"),(R,"v = self.s2/self.c2","v = self.s2/self.c2/1.01"),(R,"expected=math.exp(-self.lag*self.every*H.FINE/tau)","expected=math.exp(-1.)"),
(R,"(b.correction/(H.N0*total*scale)).max()","(b.correction/(H.N0*TOTAL*scale)).max()"),(R,"hit_fraction=float((b.hits/np.maximum(b.cell_steps, 1)).max())","hit_fraction=float((b.hits/np.maximum(b.cell_steps, 1)).min())"),
(R,"levels=bool(np.array_equal(og[:, ::round(1/SAMPLE)], GN))","levels=True"),(R,"classes=bool(np.array_equal(oc, cls))","classes=True"),
(R,"lab[s] = np.where(lab[s] < 0, lab[s-1], lab[s])","lab[s] = np.where(lab[s] < 0, -1, lab[s])"),(R,"if v in (0, 1):\n                cur = v","if v in (0, 1, 2):\n                cur = v"),
(R,"labelled = int((W[0] >= 0).sum())","labelled = int(W[0].size)"),(R,"100.*count/(labelled*units)","100.*count/(labelled*TOTAL)"),
(R,"ok = a >= 0; P24","ok = a >= -1; P24"),(R,"(W[-1][W[0] >= 0] == W[0][W[0] >= 0]).mean()","(W[-1] == W[0]).mean()"),(R,"np.abs(nf(cls[i1])-nf(cls[i0])).mean()","(nf(cls[i1])-nf(cls[i0])).mean()"),
(R,"hi = chi2.ppf(.95, 2*count+2)/2","hi = chi2.ppf(.95, 2*count)/2"),(R,"lo = chi2.ppf(.05, 2*count)/2 if count","lo = chi2.ppf(.10, 2*count)/2 if count"),
(R,"both = ((cls == 0).sum(-1) >= 2) & ((cls == 1).sum(-1) >= 2)","both = ((cls == 0).sum(-1) >= 1) & ((cls == 1).sum(-1) >= 1)"),
(R,"count += sum(1 for s in range(1, len(col)) if col[s-1] >= 0 and col[s] != col[s-1])","count += sum(1 for s in range(1, len(col)) if col[s] != col[s-1])"),
(R,"ge = lambda x, y: x is not None and x >= y-1e-12","ge = lambda x, y: x is not None and x > y+1e-12"),(R,"le = lambda x, y: x is not None and x <= y+1e-12","le = lambda x, y: x is not None and x < y-1e-12"),
(R,"L1=ge(w('none', 25, .15)['P24']","L1=ge(w('none', 50, .15)['P24']"),(R,"L2=ge(w('none', 25, 0.)['P24']","L2=ge(w('none', 25, .15)['P24']"),
(R,"L3=ge(w('kin2x0.5', 25, .15)['P24']","L3=ge(w('vsn1x2', 25, .15)['P24']"),(R,"L5=ge(w('none', 25, .15)['K400'], L['K400'])","L5=ge(w('none', 25, .15)['P24'], L['K400'])"),
(R,"L6=all(gt(w(k, 25, .15)['r'], w(k, 100, .15)['r'])","L6=any(gt(w(k, 25, .15)['r'], w(k, 100, .15)['r'])"),(R,"L7=sum(colour(k) for k in KINETICS) >= 2","L7=sum(colour(k) for k in KINETICS) >= 1"),
(R,"return cc['switches'] >= L['colour_min'] if cw['switches'] == 0","return True if cw['switches'] == 0"),(R,"w(k, 25, .30)['r'] <= w(k, 25, 0.)['r']+1e-12","w(k, 25, .30)['r'] < w(k, 25, 0.)['r']"),
(R,"L10=all(ge(R[t]['P24'], L['P24_all']) for t in R if t[3] == 'white')","L10=all(ge(R[t]['P24'], L['P24_all']) for t in R)"),
(R,"for r in rows if r['task'][3] == 'white' for v in r['levels']) <= L","for r in rows for v in r['levels']) <= L"),(R,"if r['task'][3] == 'white' for v in r['levels']) <= L['projection_hit_fraction']","if r['task'][3] == 'coloured' for v in r['levels']) <= L['projection_hit_fraction']"),(R,"abs(e['variance']-1) <= L['eta_variance']","abs(e['variance']-1) <= 1"),
(R,"abs(e['autocorrelation']-e['expected']) <= L['eta_autocorrelation']","True"),(R,"g['eta'] = bool(eta) and","g['eta'] = True or"),(R,"bool((G == G[:, :1]).all()) and","True and"),
(R,"and len(refs) == len(Q.REFERENCES) and rep is not None","and rep is not None"),(R,"        g['replay_identity'] = all(rep.values())","        g['replay_identity'] = True"),
(R,"g['no_failed_job'] = not failures","g['no_failed_job'] = True"),
(R,"mean_GN=fc['mean_GN'] <= L['fine_coarse_mean_GN']","mean_GN=True"),(R,"fine_coarse_end=fc['end'] <= L","fine_coarse_end=True or L"),
(C,"lab[last < 0] = -1","pass"),(C,"& (W[:-1] >= 0)).sum()",").sum()"),(C,"m = base >= 0","m = base >= -1"),(C,"W[58:]; base = W[:-58]","W[57:]; base = W[:-57]"),
(C,"(W[-1] == W[0])[start].mean()","(W[-1] == W[0]).mean()"),(C,">= .99-EPS,\n             L2",">= .98,\n             L2"),(C,"return b['switches'] >= 3 if","return b['switches'] >= 2 if"),
(C,"agree = res.get('items') == L","agree = True"),(C,"for k in KIN),\n             L7","for k in KIN[:2]),\n             L7"),(C,"if t[3] == 'white'))","))"),(C,"(FORECAST[k]-L[k])**2","(FORECAST[k]-L[k])")]
SP=os.path.dirname(os.path.abspath(__file__))
def run(i, t):
    d=tempfile.mkdtemp(dir=SP); env=dict(os.environ, PYTHONPATH=f'{SP}:.', PYTHONPYCACHEPREFIX=d+'/pyc', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', CUDA_VISIBLE_DEVICES='')
    if t:
        src=open(t[0]).read(); n=src.count(t[1])
        if n<1: return 'NOMATCH', t
        open(d+'/m.py','w').write(src.replace(t[1], t[2], 1)); env.update(MUT_TARGET=os.path.basename(t[0]), MUT_FILE=d+'/m.py')
    r=subprocess.run(['nice','-n','19',sys.executable,'-m','pytest','-x','-q','-p','mutplug','-p','no:cacheprovider','tests/test_lasting_fates.py'],env=env,capture_output=True,text=True)
    return ('pass' if r.returncode==0 else 'caught'), t
if __name__=='__main__':
    print('baseline', run(-1,None)[0], flush=True)
    with ThreadPoolExecutor(int(os.environ.get('MUT_WORKERS', '4'))) as ex: R_=list(ex.map(lambda q: run(*q), enumerate(L)))
    print(len(L), {k: sum(a==k for a,_ in R_) for k in ('caught','pass','NOMATCH')})
    for a,t in R_:
        if a!='caught': print(a, t)
