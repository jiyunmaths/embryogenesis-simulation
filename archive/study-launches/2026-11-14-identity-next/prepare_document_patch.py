"""Prepare, but never apply, four bounded documentation updates for review.

Audit count/time and verification time remain explicit placeholders until the
registered independent receipts exist. No scientific source or live document
is written by this helper.
"""
from __future__ import annotations

import difflib
import hashlib
import json
from pathlib import Path


REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent

README_BLOCK = '''A [crossed-history, later-division and reverse-cue battery](docs/identity_next_assessment.md)
now separates three questions about that persistence. Under either donor's
spatially indexed, evolving receptor-input history, selected G and instructed
N descendants remain distinct and regenerate in **24/24 reused preparations
per context**. The donor retains full ligand dynamics; receiver ligand still
evolves physically but cannot determine reception. This supports conditional
intracellular memory under those histories. In the fixed first six preparations,
both selected profiles retain their strict band and regenerate after a later
**64→128 split**, performed after establishment. Local G remains close to the
no-birth reference in 5/6 native-birth preparations; preparation 4 retains G but
misses the 0.01 profile-distance limit. Matched donor support restores proximity
in 6/6. Conversely, an opposing cue switches the separately selected N target
to G in 24/24 preparations per context. Regenerated G persists after withdrawal
in **24/24 shared and 21/24 local**; local preparations 13, 15 and 17 are mixed
or unresolved, with zero registered N recovery. These are selected-family
outcomes with continuing signaling, not complete tissue differentiation,
signal-independent identity or biological division. No new chemical preparation
or zygote history is added. The [external gates](docs/identity_next_external_gates.md)
still require an experimental observation/time/intervention map and qualified
general multicell mechanics before prediction and fresh 3D development.

'''

CURRENT_BULLET = '''- **Newly instructed choices show conditional intracellular memory and later transmission.**
  At identical evolving donor input, selected G/N descendants remain distinct
  and regenerate in 24/24 reused preparations per context. In the fixed first
  six, both profiles retain and regenerate through a later 64→128 split;
  native local G is close to no-birth in 5/6, despite 6/6 band retention.
  Reciprocal N→G instruction persists in 24/24 shared and 21/24 local
  preparations; the other three are mixed, not N recoveries. Continuing input,
  prescribed graph division and selected descendants bound these claims.
  [Identity battery](identity_next_assessment.md),
  [open experimental and 3D gates](identity_next_external_gates.md).
'''

CURRENT_ENTRY = '''49. **Instruction can be stored conditionally, transmitted after establishment and rewritten in reverse.**
    The fixed three-panel battery reuses the second cohort's 24 chemical
    preparations, with IDs 0–5 fixed for the inheritance panel. All 1,440 paths /
    2,496 recipient segments finish in 1,045.92 s; 39 preflight tests and
    47,569 producer gates pass, with 41 scientific files frozen. Independent
    reconstruction passes {{AUDIT_CHECK_COUNT}} checks in {{AUDIT_SECONDS}} s;
    solve-free verification takes {{VERIFICATION_SECONDS}} s, reproduces the
    audit, rejects both exact private false counts and preserves all four
    parent inventories. Selected categories agree across source clocks/solvers.
    Under each common evolving donor history, selected G/N choices remain
    distinct and regenerate in 24/24 per context. This is conditional
    intracellular memory; the supplied donor is not an isolated-cell test.
    Both selected profiles pass pre-birth establishment and regenerated strict
    retention through 64→128 in 6/6 per context and birth condition. Native local G
    matches the no-birth profile in only 5/6: preparation 4 reaches normalized
    distance 0.01165, despite retaining G. Donor-matched birth gives 6/6 proximity.
    Reverse instruction switches N→G in 24/24 per context; G persists in 24/24
    shared and 21/24 local, with zero registered N recovery. Local 13/15/17
    remain mixed or unresolved. These are rewritable selected regulatory
    choices, not complete differentiation, calibrated biological inheritance,
    signal independence or new histories. Experimental prediction still lacks
    four mapping inputs; general free multicell mechanics remains unqualified.
    Close this battery without a dose, seed or horizon rescue.
    [Assessment](identity_next_assessment.md), [frozen method](identity_next.md),
    [external gates](identity_next_external_gates.md).

'''

LEDGER_ENTRY = '''The [conditional-memory, established-birth and reverse-cue battery](identity_next_assessment.md)
is complete, independently audited and read-only verified. It reuses the same
24 second-cohort chemical preparations; inheritance uses the fixed first six
IDs, without success selection. Under either sham- or pulse-origin donor's
evolving receptor-input history, selected G/N descendants retain distinct
strict profiles and regenerate in **24/24 per context**. Receiver physical
ligand continues but has no reception edge; donor dynamics are one-way. This
supports intracellular choice conditional on these histories, not signal
independence. At the later **64→128 birth at 225**, selected G and instructed N
have already passed establishment and regeneration. Every origin/context/arm
retains and regenerates in **6/6** preparations. Native local G has no-birth
profile fidelity in **5/6**, with preparation 4 exceeding the 0.01 limit
(maximum 0.01165); its strict G band remains. Matched donor support gives 6/6
proximity. Reciprocal instruction switches the prefix-selected N target to G
in **24/24 shared and local**. After withdrawal, regenerated G persists in
**24/24 shared, 21/24 local**; local 13/15/17 are mixed or unresolved, with
**zero registered N recovery**. No mixed outcome is relabeled as recovery.
All selected categories agree across both source clocks and both solvers.
The 1,440 paths / 2,496 recipient segments finish in 1,045.92 s. All 39
preflight tests, 47,569 producer gates and {{AUDIT_CHECK_COUNT}} independent
checks pass; 41 files remain frozen. The {{VERIFICATION_SECONDS}}-s read-only
repeat reproduces the audit and rejects both private count alterations,
binding every raw case and per-case receipt; all four parents remain unchanged.
No new chemical preparation, zygote, physical division or empirical prediction
is added. The [external gates](identity_next_external_gates.md) retain four
missing experimental mapping inputs and the failed general free multicell
mechanics criteria; component regressions do not remove those failures.

'''

NOTEBOOK_ENTRY = '''Crossed input histories, later birth and reciprocal instruction completed,
**14 November 2026**:
[registration](identity_next_protocol.json), [frozen method](identity_next.md),
[assessment](identity_next_assessment.md),
[external input and mechanics gates](identity_next_external_gates.md).
The fixed battery reuses all 24 second-cohort chemical preparations, with the
first six IDs declared in advance for later-birth tests. Thirty-nine preflight
tests pass before 41 scientific files freeze. The first launch produces zero
scientific paths: its spawned worker cannot import threadpoolctl. Preserve its
root and error log. Install pinned threadpoolctl 3.6.0 in a separate temporary
runtime directory and qualify a real spawned worker's single-thread BLAS and
8-GiB address-space cap. Scientific source/configuration remain unchanged;
relaunch into a distinct output root. Four single-thread workers complete
1,440 paths / 2,496 recipient segments in 1,045.92 s; all 47,569 producer gates
pass. Independent reconstruction passes {{AUDIT_CHECK_COUNT}} checks in
{{AUDIT_SECONDS}} s. The {{VERIFICATION_SECONDS}}-s solve-free repeat is exact
apart from elapsed time, rejects both private false counts and preserves every
raw case, receipt, frozen source and all four sealed parent inventories.

At either evolving donor history, selected G and instructed N remain distinct
and regenerate in 24/24 preparations per context. The receiver keeps physical
ligand dynamics but reads the one-way donor's field; this is conditional
intracellular memory, not isolated-cell independence. Selected descendants
of both established profiles retain and regenerate through the later 64→128
split in 6/6 preparations in each context/arm. Native local G is close to
no-birth in 5/6; preparation 4 retains its band but reaches distance 0.01165,
above 0.01. Donor-matched birth retains proximity in 6/6. Reciprocal N→G
instruction is effective in 24/24 per context; regenerated G persists in 24/24
shared and 21/24 local, with no registered N return. Local 13/15/17 remain
mixed or unresolved. Clocks and solvers agree on these selected outcomes.
No dose, seed, horizon or kinetic rescue is added. Priorities 4–5 receive
bounded input/component checks (201 tests, 213 ordinal checks), not new
empirical prediction or full developmental qualification. Four experimental
mapping inputs remain absent; spatial rim-force, finer-mesh settling and one
angle-convergence gate remain failed. No new independent history, physical
3D division or biological-identity claim is made.

'''


def replace_once(text, old, new, name):
    if text.count(old) != 1:
        raise ValueError('Expected one exact insertion/replacement in '+name)
    return text.replace(old, new, 1)


def main():
    names = ['README.md', 'docs/current_state.md', 'docs/results_ledger.md', 'docs/lab_notebook.md']
    original = {name: (REPO/name).read_text() for name in names}
    proposed = dict(original)
    proposed['README.md'] = replace_once(proposed['README.md'],
        'Division occurs\nduring instruction; inheritance of an already established N state is unproved.',
        'In those cue-during-division tests, division precedes formal N verification;\nthey do not establish inheritance of an already established N state.', 'README.md')
    proposed['README.md'] = replace_once(proposed['README.md'],
        'The earlier [isolated-cell memory assay]', README_BLOCK+'The earlier [isolated-cell memory assay]', 'README.md')
    proposed['docs/current_state.md'] = replace_once(proposed['docs/current_state.md'],
        '- **Numerical progress with an open mechanics gate.**',
        CURRENT_BULLET+'- **Numerical progress with an open mechanics gate.**', 'docs/current_state.md')
    proposed['docs/current_state.md'] = replace_once(proposed['docs/current_state.md'],
        '## Unresolved objectives and external inputs', CURRENT_ENTRY+'## Unresolved objectives and external inputs', 'docs/current_state.md')
    proposed['docs/results_ledger.md'] = replace_once(proposed['docs/results_ledger.md'],
        'The [independent growing-cohort repeat]', LEDGER_ENTRY+'The [independent growing-cohort repeat]', 'docs/results_ledger.md')
    proposed['docs/lab_notebook.md'] = replace_once(proposed['docs/lab_notebook.md'],
        '## Entries\n\n', '## Entries\n\n'+NOTEBOOK_ENTRY, 'docs/lab_notebook.md')
    patch = ''.join(''.join(difflib.unified_diff(original[name].splitlines(keepends=True),
        proposed[name].splitlines(keepends=True), fromfile='a/'+name, tofile='b/'+name)) for name in names)
    target = ARCHIVE/'document_updates.patch'; target.write_text(patch)
    manifest = dict(prepared_only=True, applied=False,
        original_document_hashes={name: hashlib.sha256((REPO/name).read_bytes()).hexdigest() for name in names},
        patch_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
        required_receipt_placeholders=['AUDIT_CHECK_COUNT', 'AUDIT_SECONDS', 'VERIFICATION_SECONDS'],
        required_before_apply='Completed passing producer, independent audit and full-inventory read-only verification; fill exact receipt values and recheck original document hashes.',
        new_integrations=0, new_root_searches=0)
    (ARCHIVE/'document_updates_manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    print(json.dumps(manifest))


if __name__ == '__main__': main()
