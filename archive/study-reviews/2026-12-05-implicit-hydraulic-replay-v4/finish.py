"""Audit and report completed replays; never turn partial arrays into a pass."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile

P=Path(__file__).resolve().parent

def main():
 folders=[P/f'BDF-{h:g}-{f:g}-48' for h,f in ((.01,1),(.005,1),(.0025,1),(.005,.1))]
 assert all((folder/'summary.json').exists() for folder in folders),'Four completed summaries are required'
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MPLCONFIGDIR='/tmp/mpl-implicit')
 for script in ('audit.py','radau_audit.py','figure.py'):
  with (P/(script+'.log')).open('w') as out:
   subprocess.run([sys.executable,str(P/script)],check=True,stdout=out,stderr=subprocess.STDOUT,env=env)
 a=json.loads((P/'audit.json').read_text());r=json.loads((P/'radau-audit.json').read_text())
 local=json.loads((P/'local-comparison.json').read_text())
 water=max(x['maximum_owned_difference'][0] for x in a['comparisons'])
 salt=max(x['maximum_owned_difference'][1] for x in a['comparisons'])
 bulk=max(max(x['maximum_bulk_difference']) for x in a['comparisons'])
 film=max(max(x['maximum_film_difference']) for x in a['comparisons'])
 lift=max(x['maximum_lift_difference'] for x in a['comparisons'])
 ledger=max(x['maximum_ledger_difference'] for x in a['comparisons'])
 share=max(x['maximum_share_difference'] for x in a['comparisons'])
 budget=max(max(map(abs,x['budget_error'])) for x in a['branches'])
 bank=max(abs(x['film_error']) for x in a['branches'])
 minimum=min(x['minimum_share'] for x in a['branches'])
 data=[json.loads((folder/'summary.json').read_text()) for folder in folders]
 extension=max(s['maximum_geometry_extension'] for x in data for s in x['stats'])
 startup=max(s['scaled_error'] for x in data for stat in x['stats'] for s in stat['startups'])
 passed=bool(a['full_state_converged'] and a['maintenance'] and r['passed'] and local['passed'] and a['dry_bulk_invariants_preserved'])
 text=f'''# Repaired implicit 1314 replay: final assessment

**{'PASS' if passed else 'FAIL'}** under the registered numerical gates. This is one developmental history with four numerical clock/tolerance replays. It is not an independent biological cohort. All four replays completed through t=48.

## Full-state comparison

| Quantity | Largest common-time difference | Gate |
|---|---:|---:|
| Owned water | {water:.9g} | 1e-6 model units |
| Owned salt | {salt:.9g} | 1e-6 model units |
| Free-bulk amounts | {bulk:.9g} | 1e-6 model units |
| Film amounts | {film:.9g} | 1e-6 model units |
| Native lifts | {lift:.9g} | 1e-6 native units |
| Source ledgers | {ledger:.9g} | 1e-6 model units |
| Cavity share | {100*share:.9g} percentage points | 0.01 percentage points |

These compare maximum steps 0.01, 0.005 and 0.0025 plus tenfold tighter tolerances at 0.005 over every saved 0.005 observation, with compartment and edge identity alignment. Endpoint vectors are checked too. The complete comparisons are in `audit.json`.

## Independent method and maintenance checks

The reconstructed tighter t=44.5 failure-window comparison has maximum full-state BDF/Radau difference {local['maximum_full_state_difference']:.9g} over t=44.5–44.51. The independent final-interval Radau audit {'passed' if r['passed'] else 'failed'} over t=47.5–48, including the final geometry remap; see `radau-audit.json`. Radau replaces BDF for the amount/film/source subsystem; native lifts retain their separately controlled DOP853 integration. This does not mean Radau independently reran the entire t=43–48 history or independently integrated native lifts with Radau.

The first final-interval report incorrectly compared an in-memory tuple identity with its JSON list representation. Its numerical errors were within every gate, but the metadata check returned false. That report and audit source are preserved in `report-before-label-normalization/`. The corrected audit normalizes the two label containers, verifies that different identities still fail, records every criterion and both labels, and repeats the independent Radau integration. The registered thresholds and frozen replay source are unchanged.

Minimum dominant shares across the four replays: {', '.join(f"{100*x['minimum_share']:.6f}%" for x in a['branches'])}. Endpoint shares: {', '.join(f"{100*x['final_share']:.6f}%" for x in a['branches'])}. The same enclosed cavity {'remained' if a['maintenance'] else 'did not remain'} above 80% at all checked accepted states, fixed observations and geometry boundaries. This is sampled qualification, not certification of every dense-output point.

Maximum end-of-replay owned water/salt budget residual: {budget:.9g}. Maximum endpoint film charge/release residual: {bank:.9g}. Native slit liquid storage was zero at the registered geometry checks. Largest geometry-only tolerance extension: {extension:.9g}; no such extension is added to actual amount arrays or source ledgers. Largest boundary-startup scaled discrepancy: {startup:.9g} (gate 0.05).

## Diagnosed failure and repair

The predecessor is preserved unchanged. Its exact t=44.5 restart is reconstructed with zero prefix initial-state discrepancies and reproduces the original failure. A film-only Newton probe at an empty owner globally rescaled unrelated film banks to zero, creating a spurious Jacobian near 9.96e13. Dry-film tangent constraints alone did not repair that defect.

The repair removes global trial projection, integrates free bulk and film amounts independently, reconstructs owned amounts conservatively, and retains internal bulk state across events. Edge-specific opening events and a short conservative, error-controlled boundary startup handle first wetting. Source clocks use local elapsed time; accepted states are validated directly even when physical timestamps round to the same float. Componentwise finite differences follow each amount's tolerance. Fixtures verify trial locality/purity and the coordinate-rate identity.

V2 completed the three standard branches but stalled at tighter tolerances: its event endpoint was converted to an absolute clock and back before dense evaluation. This displaced the saved tighter endpoint by 3.74e-15 and retriggered the dry-film boundary. V3 introduced restart from the exact accepted local endpoint; v4 retains this repair. None of the final comparisons substitutes a completed v2 branch. The cold failure-window BDF/Radau comparison also uses the tighter checkpoint and tolerances. Unsuccessful relative/scaled Newton probes were not adopted. The actual water/salt, pressure, pumping, donor, wetting-scale and wall parameters are unchanged from the predecessor's continuous-native-wetness branch.

V3 cleared the failure point but failed the tolerance comparison by t=44.5. An exactly dry compartment with no incident film or mechanically opened face received a roundoff water seed around 1e-28. Its dry state is an exact invariant, but positive perturbations grow initially at about 47.45 per time unit. V4 preserves this invariant within each mechanical-switch segment: zero bulk water and constant salt only for exactly dry, non-film-endpoint, mechanically inactive compartments. A real positive initial amount, incident film or mechanical opening releases this restriction. No positive amount is rounded down. The original rate function is checked to vanish on the invariant, including 24 other-state perturbations; constant rows/columns are excluded from Newton differentiation. The fixed-observation invariant audit {'passed' if a['dry_bulk_invariants_preserved'] else 'failed'}. All four full replays above use v4 from the original t=43 state; v3 is preserved separately.

## Limits and interpretation

The earlier exact-positive native-force law remains unqualified: the predecessor had already replaced it with continuous wetness. The present result concerns that corrected branch, with explicitly recorded numerical dry-film and tolerance-limited geometry handling.

This is maintenance of an inherited cavity on prescribed moving geometry, with unlimited donor replacement and an inherited wall/pumping-area proxy. No explicit lumen wall or excluded cell volume is created. Even a numerical pass does not establish spontaneous coalescence from a zygote, a physical blastocoel, or biological shape symmetry breaking. Protocol, code hashes, failed variants and detailed local diagnostics are retained.

The dry-invariant repair qualifies the specified exact-zero initial condition. It does not establish insensitivity to real positive water seeds: the constitutive dry equilibrium can be unstable. A physical, water-conserving nucleation law and finite-seed sensitivity remain separate questions.

![Full-state refinement](implicit-refinement.png)
'''
 (P/'assessment.md').write_text(text)
 status=dict(state='complete',qualified=passed,full_state_converged=a['full_state_converged'],maintenance=a['maintenance'],radau_passed=r['passed'],cold_restart_passed=local['passed'],dry_bulk_invariants_preserved=a['dry_bulk_invariants_preserved'])
 (P/'pipeline-status.json').write_text(json.dumps(status,indent=2)+'\n')
 notebook=P.parents[2]/'docs/lab_notebook.md'
 heading='### 2026-12-05 — Invariant-preserving hydraulic replay v4: final assessment'
 if heading not in notebook.read_text():
  with notebook.open('a') as out:
   out.write(f"\n\n{heading}\n\nThe four corrected numerical replays completed through t=48. Overall registered qualification: {'PASS' if passed else 'FAIL'}. Maximum common-time owned-water/salt differences {water:.6g}/{salt:.6g}; minimum cavity share {100*minimum:.5f}%; final-interval Radau {'passed' if r['passed'] else 'failed'}. The root defect was global film-bank projection during an infeasible Newton probe. Free-bulk coordinates, unilateral film events, exact local endpoints, conservative error-controlled startup and exact dry-bulk invariants repair the numerical boundary handling without changing the predecessor's continuous-native-wetness physical branch. Native storage remains a strict zero-storage scope gate. This is one-history inherited-cavity maintenance, not formation or a new shape mechanism. See [assessment](../archive/study-reviews/{P.name}/assessment.md).\n")
 target=P.parent/(P.name+'.tar.gz')
 with tarfile.open(target,'w:gz') as tar:
  tar.add(P,arcname=P.name,filter=lambda info: None if '__pycache__' in info.name else info)
 with target.open('rb') as file:digest=hashlib.file_digest(file,'sha256').hexdigest()
 target.with_suffix(target.suffix+'.sha256').write_text(digest+'  '+target.name+'\n')
 print(json.dumps(status),digest,flush=True)

if __name__=='__main__':main()
