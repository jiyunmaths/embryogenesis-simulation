"""Write the evidence table from the verified single-geometry experiment."""
from pathlib import Path
import sys,json
def report(S,out):
    v=json.loads((S/'verification.json').read_text()); levels=v['levels'];end=levels[-1]
    assert v['successive_pairs'] and all(r['checks_passed'] for r in levels)
    storage=json.loads((S/'storage.json').read_text())
    assert storage['status']=='completed'
    pr=json.loads((S/'pressure_audit.json').read_text()); p=pr[-1]
    ix=next(i for i,a in enumerate(p['cuts']) if a['distance_um']==.0353125);sec=p['cuts'][ix]
    k0,k1,k2=v['successive_pairs'][0];a,b=levels[k1:k2+1]
    f=lambda n:f'{n:.5g}'
    parents=levels[0]['port_area']
    lines=[
       '# Does the flow through the fixed t=16 slit pass the two-refinement test?',
       f"**Yes.** The first consecutive passing changes were {a['relative_change']*100:+.2f}% and {b['relative_change']*100:+.2f}%. The latter gave {f(b['Q'])} µm³/s under 1 Pa.",
       (f"The wider refinement covered at least 85% of the marking weight in each half and changed the flow by a further {100*end['relative_change']:+.2f}%, giving **{f(end['Q'])} µm³/s**. "+
        ('It passed the same 5% comparison.' if abs(end['relative_change'])<.05 else 'It missed the 5% comparison. The first pair therefore does not establish robustness to the choice of refinement region.')),
       '![Pressure variation near the two ends, port flow and percentage change with refinement](pressure_and_flow.png)',
       '## What changed with refinement',
       '| Axial level | Tetrahedra | Mixed unknowns | Flow under 1 Pa (µm³/s) | Change |\n|---:|---:|---:|---:|---:|\n'+'\n'.join(
       '| '+str(r['level'])+(' (broader)' if r['broader_marking'] else '')+f" | {r['tetra']:,} | {r['dofs']:,} | {r['Q']:.5e} | "+('—' if r['relative_change'] is None else f"{100*r['relative_change']:+.3f}%")+' |' for r in levels),
       'The denominator is the preceding mesh’s flow. The second update narrowly missed 5% and was counted as a failure. Every update split selected elements along their axial span. Both port areas stayed at '+f"{parents[0]:.7g} and {parents[1]:.7g} µm². The total wet volume stayed at {end['surface']['volume']:.10g} µm³. The independently reconstructed mesh remained a single face-connected region with positive oriented element volumes and unchanged exterior area.",
       f"The verifier integrated the saved velocity on both ends and 48 interior planes on every mesh. The worst disagreement across all levels was {100*max(r['section_relative'] for r in levels):.3g}% of the net flow. On the broadest mesh it was {100*end['section_relative']:.3g}%. Viscous work agreed with the work from the imposed pressure difference to within {100*max(abs(r['power_ratio']-1) for r in levels):.3g}% on every mesh.",
       '## Where the pressure falls',
       f"The flow-weighted pressure near the two ports approached the same interior value from opposite directions. At sections just {sec['distance_um']:.5f} µm in from each end of the 2 µm slit, the remaining difference was {sec['interior_drop_flow_weighted_Pa']:.3g} Pa. The area-weighted difference there was {sec['interior_drop_area_weighted_Pa']:.3g} Pa. Both measures place the pressure variation near the two narrow ends. Since the boundary conditions prescribe normal traction, the pointwise or mean port pressure need not equal the applied reservoir value.",
       f"The fine mesh still has individual discontinuous pressure values ranging from {p['cell_pressure_minmax_Pa'][0]:.3g} to {p['cell_pressure_minmax_Pa'][1]:.3g} Pa. We have checked the integrated flow. We have no comparable convergence result for those pointwise pressures or local wall tractions. Two small successive changes are an operational mesh test and do not bound the error against the continuum solution.",
       '## What this says about closure',
       'All meshes subdivide the same saved wet polyhedron. Its small finite port areas are inherited. This test gives a rate for that geometry only. Whether the contact line closes during unloading still requires independently refined moving walls and a stated wetting or closure law. The near-wall traction also needs a separate comparison before it can drive contact-line motion.',
       '## Resource and reproduction record',
       f"The regular two-change test finished within the original 130,000-tetrahedron ceiling. The memory forecast for the broader mesh exceeded the registered 34 GiB ceiling. Storing the factors on disk reproduced the known level-3 flow with a relative difference of {storage['reference_relative_delta']:.2g}. The same assembled equations and the full 85% mesh were then solved using {storage['actual_RSS_GiB']:.2f} GiB peak resident memory and {storage['actual_factor_GiB']:.2f} GiB of temporary factors on the data drive.",
       '[Registered test](protocol.md) · [Conditional resource extension](extension.md) · [Matched storage control](storage_control.md) · [Methods and reproduction](method.md) · [Independent flow checks](verification.json) · [Pressure measurements](pressure_audit.json)'
    ]
    Path(out).write_text('\n\n'.join(lines)+'\n')
if __name__=='__main__':report(Path(sys.argv[1]),sys.argv[2])
