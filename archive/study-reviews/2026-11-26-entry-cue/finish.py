"""Publish the independent two-anchor reference review as soon as all output is available."""
import json
from pathlib import Path
import time

from check_maps import E, M, PRIMARY, NATIVE, S, main as check_maps

HERE = Path(__file__).resolve().parent


def finish():
    while not (PRIMARY / 'result.json').exists():
        time.sleep(30)
    check_maps()
    result = E.R.read(PRIMARY/'result.json')
    reference = E.R.read(PRIMARY/'reference-maps.json')
    native = E.R.read(NATIVE/'native-maps.json')
    maps_agree = reference == native
    audit = E.R.read(HERE/'cross-check.json')
    independent = S.score(PRIMARY)
    independent['eps_star'] = {
        clock: {str(history): value for history, value in thresholds.items()}
        for clock, thresholds in independent.get('eps_star', {}).items()
    }
    complete = bool(result['qualified'] and independent['agree'] and len(audit['current_reference']) == 108)
    worst = max((r[a]['max_log'] for r in audit['current_reference'] for a in M.ANCHORS), default=None)
    report = dict(qualified=complete, reference_count=len(audit['current_reference']),
                  complete_signed_arm_rows=len(reference), all_native_maps_agree=maps_agree,
                  native_reference_discrepancies=audit['native_reference_discrepancies'],
                  max_reference_vs_native_at_anchors=worst, reference_gates=result['gates'],
                  last_cleavage_solver_check=result['both_anchor_check'],
                  signed_run_checks=result['gate_values'], t24_items=independent,
                  registration_sha256=result['registration_sha256'])
    E.write_json(HERE/'final-reference-review.json',report)
    path = E.REPO/'docs/entry_cue_part_a_assessment.md'
    if complete and maps_agree:
        summary = ('**Reference validation complete.** All 108 BDF/Radau replays passed the registered checks. '
                   'The BDF lineage maps agree with the native-knot classifications at both scoring times. '
                   f'The largest absolute log concentration discrepancy against the supplemental native-knot '
                   f'replay was {worst:.3g}.')
        if audit['native_reference_discrepancies']:
            count = len(audit['native_reference_discrepancies'])
            summary += (f' The independent review lists {count} supplemental comparison'
                        f'{"s" if count != 1 else ""} outside tolerance.')
    else:
        summary = (f'**Reference review requires attention.** Registered qualification passed: {complete}. '
                   f'Agreement with all native-knot lineage maps: {maps_agree}. '
                   'The table below describes the supplemental replay.')
    summary += ' [Independent final review](../archive/study-reviews/2026-11-26-entry-cue/final-reference-review.json)'
    before = path.read_text()
    marker = 'These results come from a completed, independent integration'
    lines = before.splitlines()
    for i, line in enumerate(lines):
        if line.startswith(marker):
            lines[i] = summary
            path.write_text('\n'.join(lines)+'\n')
            break
    print('Final assessment published:',path,flush=True)


if __name__ == '__main__':
    finish()
