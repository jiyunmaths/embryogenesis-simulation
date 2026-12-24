"""Independent common-frame, focal-cell recount from the native tracks, XYZ and reporter arrays."""
import json
import math
from collections import defaultdict
from statistics import mean

import numpy as np

from benchmarks.stage_response.double_positive_formation import ROOT, sha
from benchmarks.stage_response.sister_distance_match import PARENT, PLAIN, REVIEW
from benchmarks.stage_response.sister_marker_order_audit import compare_trace, event, native_tracks


def audit():
    output = json.loads((REVIEW/'result.json').read_text())
    main = output['analyses']['primary']
    recorded = json.loads((REVIEW/'candidate_geometry.json').read_text())
    previous = json.loads((PARENT/'summary.json').read_text())
    specs = json.loads((ROOT/'benchmarks/stage_response/raw_division_config.json').read_text())['recordings']
    total_tracks, checks, matched = 0, 0, 0
    max_error = 0.
    for unit, report in main['units'].items():
        tracks, _ = native_tracks(unit,specs[unit],previous['movie_flow'][unit])
        total_tracks += len(tracks)
        siblings = defaultdict(list)
        with np.load(PLAIN/'plain'/specs[unit]['file']) as z:
            lookup = {key:i for i,key in enumerate(z['Name'])}
            coords = np.column_stack([z['Centroid_X'],z['Centroid_Y'],z['Centroid_Z']])
        by_daughter = {}
        for t in tracks:
            siblings[t['mother']].append(t)
            by_daughter[t['name']] = {int(n.split('_')[0]):coords[lookup[n]] for n in t['nodes']}
        geometry = {(r['focal'],r['other']):r for r in recorded[unit]}
        assert len(geometry)==len(recorded[unit])
        eligible = {}
        true = {}
        all_controls = {}
        selected_controls = {}
        used = {}
        for t in tracks:
            focal,mom = t['name'],t['mother']
            sister = next(s for s in siblings[mom] if s['name']!=focal)
            true[mom] = int(event(compare_trace(t['trace'],sister['trace'],[0,0]),False))
            candidates,selected,names=[],[],[]
            for c in tracks:
                other = c['name']
                if c['root']==t['root'] or abs(c['birth']-t['birth'])>4:
                    continue
                common=sorted(by_daughter[focal].keys() & by_daughter[other].keys() & by_daughter[sister['name']].keys())
                dr,dc=[],[]
                for fr in common[:5]:
                    anchor_position=by_daughter[focal][fr]
                    dr.append(math.dist(anchor_position,by_daughter[sister['name']][fr]))
                    dc.append(math.dist(anchor_position,by_daughter[other][fr]))
                call=int(event(compare_trace(t['trace'],c['trace'],[0,0]),False))
                row=geometry[focal,other]
                assert row['comparison_frame']==common[0] and row['control']==call and row['real']==true[mom]
                distances=(dr[0],dc[0],math.sqrt(mean(math.log(v/w)**2 for v,w in zip(dc,dr,strict=True))))
                for k,value in zip(('sister_distance','other_distance','rms_log_gap'),distances,strict=True):
                    error=abs(row[k]-value)
                    assert error<1e-11
                    max_error=max(max_error,error)
                candidates.append(call)
                checks += 1
                if .8*dr[0]<=dc[0]<=1.25*dr[0]:
                    names.append(other)
                    used[tuple(sorted([focal,other]))]=call
                    selected.append(call)
            if names:
                eligible[mom,focal]=set(names)
                all_controls[mom,focal]=mean(candidates)
                selected_controls[mom,focal]=mean(selected)
                matched+=len(selected)
        assert eligible=={(r['mother'],r['focal']):set(r['selected']) for r in report['anchor_results']}
        mothers=sorted({k[0] for k in eligible})
        assert len(mothers)==report['families'] and sum(true[k] for k in mothers)==report['sister_events']
        assert len(used)==report['control_pairs'] and sum(used.values())==report['control_events']
        for k,control in [('spatial',selected_controls),('time_only',all_controls)]:
            rate=mean(mean(v for (m,_),v in control.items() if m==mother) for mother in mothers)
            assert abs(rate-report[k])<1e-14
        assert len(geometry)==sum(1 for t in tracks for c in tracks if t['root']!=c['root'] and abs(t['birth']-c['birth'])<=4)
    summary=main['combined']
    for k in ['sister','spatial','time_only']:
        assert abs(summary[k]-mean(r[k] for r in main['units'].values()))<1e-14
    audit=dict(status='passed',raw_daughter_paths=total_tracks,three_dimensional_directed_comparisons=checks,
               primary_matched_uses=matched,max_absolute_discrepancy=max_error,
               result_sha256=sha(REVIEW/'result.json'),geometry_sha256=sha(REVIEW/'candidate_geometry.json'))
    (REVIEW/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))


if __name__=='__main__':
    audit()
