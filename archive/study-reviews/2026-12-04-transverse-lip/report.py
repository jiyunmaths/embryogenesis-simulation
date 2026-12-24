from pathlib import Path
import json,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
def output(S):
    rd=lambda f:json.loads((S/f).read_text())
    doc=rd('summary.json');L=doc['levels'];aud=rd('independent_audit.json')
    assert len(L)==len(aud) and len(L)>=3 and all(r['valid'] for r in L)
    last=L[-1];R=np.array([[p['reaction_pN'] for p in r['patches']] for r in L]);T=np.array([[p['stress_pN'] for p in r['patches']] for r in L])
    C=np.diff(R,axis=0)/abs(R[:-1]);CT=np.diff(T,axis=0)/abs(T[:-1]);G=abs(T-R)/abs(R)
    both=(abs(C[-2:])<.05).all(axis=0);tb=(abs(CT[-2:])<.05).all(axis=0);agree=G[-1]<.05
    assert np.array_equal(both,last['two_reaction']) and np.array_equal(tb,last['two_trace']) and np.array_equal(agree,last['agree'])
    names=[p['name'].replace('-outer-edge','').replace('-',' ') for p in last['patches']]
    kval=[r['level'] for r in L];labels=['base']+['R'+str(k) for k in kval[1:]]
    colors=ListedColormap(['#daede7','#f8debc','#edbb9d','#dd958a']);norm=BoundaryNorm([0,5,10,20,1e10],4)
    fig,ax=plt.subplots(1,1,figsize=(9.2,3.8),layout='constrained')
    mat=np.column_stack([abs(C.T),abs(CT.T),G.T])*100;ax.imshow(mat,aspect='auto',cmap=colors,norm=norm)
    lab=[f'{a}→{b}' for a,b in zip(labels,labels[1:])]
    for i in range(4):
        for j,x in enumerate(mat[i]):
            ax.text(j,i,f'{x:.2f}',ha='center',va='center',fontsize=10)
    ax.set_xticks(range(mat.shape[1]),lab+lab+labels);ax.set_yticks(range(4),names)
    n=len(lab);ax.axvline(n-.5,c='white',lw=4);ax.axvline(2*n-.5,c='white',lw=4)
    for pos,txt in [((n-1)/2,'Wall reaction'),(n+(n-1)/2,'Stress trace'),(2*n+(len(labels)-1)/2,'Trace vs reaction')]:
        ax.text(pos,-.68,txt,ha='center',va='bottom',fontweight='bold',clip_on=False)
    ax.set_title('Four outer-edge patches on the fixed slit under 1 Pa',pad=32)
    ax.set_xlabel('Absolute difference (%)    ·    Green cells meet the strict 5% criterion')
    fig.savefig(S/'four_patches.png',dpi=170);plt.close(fig)
    lines=['# Does transverse refinement stabilize the four outer wall forces?',
        f"**{int(both.sum())}/4** signed wall reactions changed by less than 5% on both successive refinements. On the finest mesh **{int(agree.sum())}/4** direct stress estimates agreed with their corresponding wall reaction within 5%. **{int((both&agree).sum())}/4 passed both requirements.** The stress trace itself changed by less than 5% twice on {int(tb.sum())}/4 patches.",
        '![Successive changes and estimator differences for four patches](four_patches.png)',
        '## Signed forces on the same physical surfaces',
        'The positive sign denotes an outward force on the wall. An attonewton (aN) is 10⁻¹⁸ N. The two change columns divide the signed change in reaction by the magnitude of the preceding reaction. The mismatch column is absolute and uses the final reaction magnitude.',
        '| Patch | Base reaction (aN) | R1 reaction (aN) | R2 reaction (aN) | Base to R1 | R1 to R2 | R2 stress trace (aN) | R2 mismatch |\n|---|---:|---:|---:|---:|---:|---:|---:|\n'+'\n'.join(f'| {nm} | {R[0,i]*1e6:+.3f} | {R[1,i]*1e6:+.3f} | {R[2,i]*1e6:+.3f} | {C[0,i]*100:+.3f}% | {C[1,i]*100:+.3f}% | {T[2,i]*1e6:+.3f} | {G[2,i]*100:.3f}% |' for i,nm in enumerate(names)),
        '## What was refined and checked',
        '| Mesh | Tetrahedra | Largest width span | Largest depth span | Boundary faces per target | Flow under 1 Pa (µm³/s) |\n|---|---:|---:|---:|---:|---:|\n'+'\n'.join(f"| {lb} | {r['tetra']:,} | {max(a['width_max'] for a in au['volume_resolution']):.4f} | {max(a['depth_max'] for a in au['volume_resolution']):.4f} | "+(' / '.join(map(str,sorted(set(au['faces_per_patch'])))))+f" | {r['Q']:.6e} |" for lb,r,au in zip(labels,L,aud)),
        f"The width and depth fractions refer to local cross-sections of the triangular wedges. Their maxima were halved on each update. All old vertices stayed fixed and the complete channel remained in the solve. Relative to the starting flow, the finest estimate changed by {100*(last['Q']/L[0]['Q']-1):+.2f}%. The worst discrepancy between the two ends and 48 interior cuts was {100*max(r['cut_relative'] for r in L):.3g}% over the three meshes.",
        f"All four physical areas, centroids and normals matched their parent triangles. The unit-pressure reaction test passed on every patch. The second calculation of stress from the stored velocities and pressures reproduced the original trace integrals to {max(max(a['stress_quadrature_relative_discrepancy']) for a in aud):.2g} relative difference. That check verifies quadrature and arithmetic only.",
        '## Scope',
        'These scores apply to four outer-edge triangles on a single stationary polyhedron. They do not establish pointwise wall stress, the behavior of the other twelve patches, or whether the moving junction closes. The optional 8-width/48-depth subdivision exceeded the 650,000-tetrahedron ceiling during mesh construction. No value from that mesh enters either test.',
        '[Registered test](protocol.md) · [Definitions and reproduction](method.md) · [Per-mesh forces and solver checks](summary.json) · [Independent geometry and stress audit](independent_audit.json)']
    from meshes import WALL,valid
    valid(WALL,'n10_wall.json')
    prev={p['name']:p for p in json.loads((WALL/'n10_wall.json').read_text())}
    alternate=np.array([prev[p['name']]['reaction_pN'] for p in last['patches']])
    gap=(R[-1]-alternate)/abs(alternate)
    lines.insert(lines.index('## Scope'),
       f"The earlier joint refinement started on the original 16,776-element triangulation of the same polyhedron. Its finest outer-edge reactions were {alternate[0]*1e6:+.2f} aN on the left floor and {alternate[2]*1e6:+.2f} aN on the right floor, with matching roof values at this precision. The final reactions here differ in magnitude by {100*min(abs(gap)):.1f}–{100*max(abs(gap)):.1f}% of those earlier estimates. This cross-mesh diagnostic falls outside the present two-change rule.")
    (S/'assessment.md').write_text('\n\n'.join(lines)+'\n')
    decision=dict(names=names,two_reaction=both.tolist(),two_stress=tb.tolist(),final_agreement=agree.tolist(),both=(both&agree).tolist(),final_mismatch_pct=(G[-1]*100).tolist(),reaction_change_pct=(C*100).tolist(),trace_change_pct=(CT*100).tolist(),earlier_joint_reaction_aN=(alternate*1e6).tolist(),signed_difference_vs_earlier_joint_pct=(100*gap).tolist())
    (S/'decisions.json').write_text(json.dumps(decision,indent=1)+'\n')
if __name__=='__main__':output(Path(sys.argv[1]))
