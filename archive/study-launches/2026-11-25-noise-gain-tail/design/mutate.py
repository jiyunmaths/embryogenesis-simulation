import os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
R='benchmarks/stage_response/noise_gain_settled.py'; C='archive/study-launches/2026-11-25-noise-gain-tail/design/score_noise_gain_settled.py'
L=[(R,"B=20261210","B=20261205"),(R,"TOTAL, V1_TOTAL, CONTINUE_TO = 600, 300, 3000","TOTAL, V1_TOTAL, CONTINUE_TO = 500, 300, 3000"),(R,"600, 300, 3000","600, 300, 2000"),(R,"CONT_RTOL, CONT_ATOL = 1e-10","CONT_RTOL, CONT_ATOL = 1e-6"),
(R,"rest_rate=1e-6","rest_rate=1e-5"),(R,"rest_eigenvalue=-.001","rest_eigenvalue=0."),(R,"total-Q.NOISE_UNITS","total"),(R,"        Q.TAIL_UNITS = old","        pass"),(R,"max(1., total/V1_TOTAL)","1."),
(R,"rate.append(float(np.abs(f(0., y)/sc).max()))","rate.append(float(np.abs(f(0., y)/sc).mean()*0))"),(R,"linalg.eigvals(jacobian(f, y)).real.max()","linalg.eigvals(jacobian(f, y)).real.min()"),
(R,"rate=max(rate)","rate=min(rate)"),(R,"eigenvalue=max(eig)","eigenvalue=min(eig)"),(R,"completed=ok","completed=True"),(R,"final_class=same","final_class=True"),
(R,"f = field(kinetics, gains[h])","f = field(kinetics, gains[0]*0+1)"),(R,"np.asarray(end_cls[li][h])","np.asarray(end_cls[0][h])"),(R,"M.modify(M.factors(kinetics))\n    def","M.modify({})\n    def"),
(R,"st[:, -1], gains","st[:, 0], gains"),(R,"(float(t0), float(to))","(0., float(to))"),(R,"t_eval=[float(to)])","t_eval=[float(t0)])"),
(R,"lv['hit_fraction'] *= rebase(total_units)","lv['hit_fraction'] *= 1."),(R,"lv['projection_rate'] *= rebase(total_units)","lv['projection_rate'] *= 1."),
(R,"1-(1-a)*rebase(total)","a"),(R,"with horizon(total):","with horizon(300):"),(R,"capture=True)\n    started","capture=True) if False else Q.run_batch(task, out_dir, seed=Q.SEED, noise_units=noise_units, total_units=total_units, histories=histories, capture=True)\n    started"),
(R,"reshape(vectors, Q.REPLICATES, H.N0); n","reshape(vectors, Q.REPLICATES, H.N0)[::-1]; n") if False else (R,"d = msb+(R-1)*mse","d = msb") ,
(R,"y-c[None]-r[:, None]+g","y-c[None]"),(R,"2*vectors*(n-1)), sse","2*Q.VECTORS*(n-1)), sse"),(R,"v = 2*Q.VECTORS","v = Q.VECTORS"),(R,"B[rng.integers(0, v, v)]","B"),
(R,"np.quantile(boot, .05)","np.quantile(boot, .5)"),(R,"(cls[i] != cls[-1]).mean()","(cls[0] != cls[-1]).mean()"),(R,"T[1:][k[-1]]","T[1:][k[0]]"),
(R,"np.array_equal(m, old['times']) and ",""),(R,"np.array_equal(case['cls'][:, :n], old['cls']) and ",""),(R,"np.array_equal(case['GN'][:, :n], old['GN']) and ",""),(R," and np.array_equal(case['gains'], old['gains'])",""),
(R,"return all(prefix_equal(cases(t), v1(t)) for t in Q.tasks())","return all(prefix_equal(cases(t), v1(t)) for t in Q.tasks()[:5])"),
(R,"ok &= not np.array_equal(a['gains'], b['gains']) if t[2] > 0 else","ok &= True if t[2] > 0 else"),(R,"else not np.array_equal(a['GN'], b['GN'])","else True"),
(R,"max(x['rate'] for x in s) <= LIMITS['rest_rate']","min(x['rate'] for x in s) <= LIMITS['rest_rate']"),(R,"max(x['eigenvalue'] for x in s) <= LIMITS","min(x['eigenvalue'] for x in s) <= LIMITS"),
(R,"rest_completed=all(","rest_completed=any("),(R,"final_class=all(x","final_class=any(x"),(R,"g.update({k: bool(x) for k, x in rg.items()}); v.update(rv)\n    g['normals","v.update(rv)\n    g['normals"),
(R,"len(rows) == len(Q.tasks()) and ",""),(R,"len(refs) == 2*len(Q.REFERENCES) and ",""),(R," and rep is not None",""),(R,"abs(x-y) <= 1e-12) for x, y in two)","True) for x, y in two)"),
(R,"f['kind'] != 'batch' or f['part'] == part","f['part'] == part"),(R,"f['kind'] != 'batch' or f['part'] == part","True"),(R,"allrefs = refs['A']+refs['B']","allrefs = refs['A']"),
(R,"['gates']['prefix'] = prefix_gate(cs['A'])","['gates']['prefix'] = True"),(R,"['gates']['fresh'] = fresh_gate(cs['A'], cs['B'])","['gates']['fresh'] = True"),(R,"= all(res['parts'][p]['gates'].values())","= any(res['parts'][p]['gates'].values())"),
(R,"+[V1/'result.json']",""),(R,"Path(out_dir)/part, seed=seed","Path(out_dir)/part, seed=SEEDS['B']"),(R,"reference(arg, seed, **","reference(arg, SEEDS['B'], **"),(R,"for p in parts for c in refs]","for p in parts[:1] for c in refs]"),(R,"if t[2] > 0}","}"),
(C,"bool(a) == bool(b)","True"),(C,"!= bool(v1[k])","== bool(v1[k])"),(C,"if A['qualified'] and B['qualified']:","if A['qualified'] or B['qualified']:"),(C,"A_checks=bool(res['parts']['A']['qualified'])","A_checks=bool(B['qualified'])"),(C,"B_checks=bool(B['qualified'])","B_checks=True"),
(C,"bool(B['items'][k]) for k in TEN}, A_checks","bool(res['parts']['A']['items'][k]) for k in TEN}, A_checks"),(C,"if res['parts'][q]['qualified']:","if True:"),(C,"for k in ITEMS)/len(ITEMS)","for k in ITEMS)/11"),(C,"if 'items' not in res['parts']['B']:","if False:"),(C,"if A['qualified']:\n        out.append('Part A","if B['qualified']:\n        out.append('Part A")]
SP=os.path.dirname(os.path.abspath(__file__))
def run(i, t):
    d=tempfile.mkdtemp(dir=SP); env=dict(os.environ, PYTHONPATH=f'{SP}:.', PYTHONPYCACHEPREFIX=d+'/pyc', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', CUDA_VISIBLE_DEVICES='')
    if t:
        src=open(t[0]).read(); n=src.count(t[1])
        if n<1: return 'NOMATCH', t
        open(d+'/m.py','w').write(src.replace(t[1], t[2], 1)); env.update(MUT_TARGET=os.path.basename(t[0]), MUT_FILE=d+'/m.py')
    r=subprocess.run(['nice','-n','19',sys.executable,'-m','pytest','-x','-q','-p','mutplug','-p','no:cacheprovider','tests/test_noise_gain_settled.py','-k','not full_run'],env=env,capture_output=True,text=True)
    return ('pass' if r.returncode==0 else 'caught'), t
if __name__=='__main__':
    print('baseline', run(-1,None)[0], flush=True)
    with ThreadPoolExecutor(7) as ex: R_=list(ex.map(lambda q: run(*q), enumerate(L)))
    print(len(L), {k: sum(a==k for a,_ in R_) for k in ('caught','pass','NOMATCH')})
    for a,t in R_:
        if a!='caught': print(a, t)
