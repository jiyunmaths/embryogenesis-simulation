"""Extra comparison with the predecessor at the same physical halfway cuts."""
from pathlib import Path
import sys,shutil,json,numpy as np
import flow
from sections import integrate
def main(S):
    dest=S/'matched';dest.mkdir(exist_ok=True);shutil.copyfile(S/'end3_mesh.npz',dest/'end3_mesh.npz')
    # Capture the unrestricted cellwise affine field used for the original section integrals.
    hold={}
    def capture(x,u,s):
        if not hold:hold.update(x=x,u=u)
        return integrate(x,u,s)
    flow.integrate=capture;flow.run(dest,'end3',(1.,-1.,0.))
    z=np.load(dest/'end3_mesh.npz');x=z['xstations'];a=(x[1:]+x[:-1])/2
    all_heads=json.loads((dest/'end3_flow.json').read_text())['results'];U=all_heads[0]
    np.testing.assert_allclose(all_heads[1]['flux'],-np.array(U['flux']),rtol=1e-9,atol=1e-20)
    assert not np.any(all_heads[2]['flux'])
    oldpath=Path(__file__).resolve().parent.parent/'2026-12-03-swept-neck'/'verification.json'
    O=json.loads(oldpath.read_text())['runs']['end3']['windows'][-1]
    planes=np.array([integrate(hold['x'],hold['u'],i)[0] for i in a])
    d=dict(planes=a.tolist(),prior_rates=O['independent_half_flux'],prior_end=O['conductance'],prior_abs=O['max_half_abs'],prior_relative=O['max_half_relative'],rates=planes.tolist(),end=U['Q'],abs_error=float(max(abs(planes-U['Q']))),relative=float(max(abs(planes/U['Q']-1))))
    np.testing.assert_allclose(U['flux'],json.loads((S/'end3_flow.json').read_text())['results'][0]['flux'],rtol=1e-7,atol=1e-19)
    np.savez_compressed(dest/'affine_velocity.npz',xyz=hold['x'],velocity=hold['u'])
    (S/'matched_half.json').write_text(json.dumps(d,indent=1)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]))
