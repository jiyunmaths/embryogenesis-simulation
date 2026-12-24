"""Pseudo-arclength continuation of the clamped coexpression branch through its fold.
Reports external source u(s) needed for a uniform shared-pool equilibrium, and
uniform (ligand-inclusive) and transverse (clamped) eigenvalues along it."""
import json, sys, numpy as np
sys.path.insert(0,'.')
from embryo import identity_mode_ramp as M
parent=json.load(open('docs/fresh_identity_protocol.json'))
model,_=M.make_model(parent,'shared',1)
kdf=model.ligand['kdf']
def G(z):  # z=(x,F)
    return model.cell.rhs(z[:4],z[4])
def J(z):
    A=model.cell.jacobian(z[:4],z[4]); b=model.cell.signal_derivative(z[:4],z[4])
    return np.c_[A,b]
z=np.r_[parent['initial_cell'],parent['common_signal']]
# initial tangent: increasing F
t=np.linalg.svd(J(z))[2][-1]; t*= np.sign(t[4])
ds=1e-3; rows=[]
for k in range(30000):
    zp=z+ds*t
    for it in range(30):
        R=np.r_[G(zp), t@(zp-z)-ds]
        JJ=np.vstack([J(zp),t])
        dz=np.linalg.solve(JJ,-R); zp=zp+dz
        if np.max(abs(dz))<1e-13: break
    tn=np.linalg.svd(J(zp))[2][-1]
    if tn@t<0: tn=-tn
    z,t=zp,tn
    x,F=z[:4],z[4]
    u=kdf*F-model.production(np.r_[x,F])[0]
    Ju,A=M.blocks(model,x,F)
    rows.append(dict(x=x.tolist(),F=F,u=u,G=x[0],N=x[1],uni=float(np.max(np.linalg.eigvals(Ju).real)),tr=float(np.max(np.linalg.eigvals(A).real))))
    if x[1]<0.05 or F<0.04 or x.min()<0: break
Fs=np.array([r['F'] for r in rows]);us=np.array([r['u'] for r in rows])
iF=int(np.argmax(Fs)); iu=int(np.argmax(us))
tr=np.array([r['tr'] for r in rows]); uni=np.array([r['uni'] for r in rows])
i0=int(np.argmax(tr>0))
print('clamped fold: F=%.6f u=%.6f idx %d'%(Fs[iF],us[iF],iF))
print('first transverse>0: F=%.6f u=%.6f idx %d'%(Fs[i0],us[i0],i0))
print('uniform-branch fold (max u): F=%.6f u=%.6f idx %d; uniform eig there %.4f'%(Fs[iu],us[iu],iu,uni[iu]))
iuu=int(np.argmax(uni>0)); print('first uniform>0: F=%.6f u=%.6f idx %d'%(Fs[iuu],us[iuu],iuu))
w=(np.arange(len(rows))>=i0)&(np.arange(len(rows))<=iu)
print('window u width %.3e ; max transverse eig in window %.4f'%(us[iu]-us[i0], tr[w].max() if w.any() else np.nan))
for i in list(range(max(0,iF-6),min(len(rows),iu+8)))[::2]:
    r=rows[i];print('F %.6f u %.6f G %.3f N %.3f uni %+.4f tr %+.4f'%(r['F'],r['u'],r['G'],r['N'],r['uni'],r['tr']))
json.dump(rows,open(sys.argv[1],'w'))
