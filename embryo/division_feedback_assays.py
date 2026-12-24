"""Registered common-entry feedback withdrawal and fixed-family measurements.

This assay does not change a solver or a checkpoint schema. Feedback withdrawal
changes two existing material coefficients, retaining the developmental state.
"""
from copy import deepcopy
import numpy as np


def withdraw_feedback(sim, origin=16.2):
    expected = dict(cg=.25, ca=.35, chi=0.)
    if sim.time != origin or sim.host.divisions:
        raise ValueError('Withdraw once at the registered intact common entry')
    if any(sim.feedback_spec[k] != v for k, v in expected.items()):
        raise ValueError('Unexpected source feedback; do not silently relabel it')
    before = deepcopy(sim.feedback_spec)
    sim.feedback_spec = dict(before, cg=0., ca=0.)
    return dict(time=origin, before=before, after=deepcopy(sim.feedback_spec))


def original_feedback_signature(signature):
    """Undo only the declared cg/ca intervention for exact entry comparison."""
    result = deepcopy(signature)
    s = result['feedback_spec']
    if (s['cg'], s['ca'], s['chi']) not in ((.25, .35, 0.), (0., 0., 0.)):
        raise ValueError('Undeclared material or polarity intervention')
    s.update(cg=.25, ca=.35)
    return result


def moran(graph, concentration):
    graph, concentration = np.asarray(graph), np.asarray(concentration)
    if not np.isfinite(graph).all() or np.any(graph < 0):
        raise ValueError('Nonnegative finite graph required')
    if not np.isfinite(concentration).all() or np.any(concentration <= 0):
        raise ValueError('Positive finite concentration required')
    z = np.log(concentration); z -= z.mean()
    denominator = graph.sum()*(z@z)
    return None if denominator <= 1e-24 else float(len(z)*(z@graph@z)/denominator)


def family_measurement(row, entry):
    """Same 32 entry families and original sister mask for all four arms."""
    families = sorted(entry['addresses'])
    if len(families) != 32 or len(set(families)) != 32 or any(len(a) != 5 for a in families):
        raise ValueError('Complete 32-mother entry required')
    addresses = row['addresses']
    wave = len(addresses) == 64
    if len(addresses) not in (32, 64) or len(set(addresses)) != len(addresses):
        raise ValueError('Only intact no-division or whole-wave endpoints qualify')
    transfer = np.zeros((len(addresses), 32))
    for i, address in enumerate(addresses):
        if len(address) != (6 if wave else 5):
            raise ValueError('Mixed or additional generations cannot be pooled')
        family = address[:-1] if wave else address
        if family not in families: raise ValueError('Unknown family')
        transfer[i, families.index(family)] = 1.
    np.testing.assert_array_equal(transfer.sum(0), 2. if wave else 1.)
    volume = np.asarray(row['volumes']); n = np.asarray(row['paths']['2']['concentrations'])[0, 0]
    if np.any(volume <= 0) or not np.isfinite(volume).all(): raise ValueError('Invalid volume')
    family_volume = transfer.T@volume
    family_n = (transfer.T@(volume*n))/family_volume
    graph = transfer.T@np.asarray(row['conductance'])@transfer
    np.fill_diagonal(graph, 0.)
    np.testing.assert_allclose(graph, graph.T, rtol=1e-14, atol=1e-14)
    parents = np.asarray([entry['parents'][entry['addresses'].index(a)] for a in families])
    mask = parents[:, None] != parents[None, :]
    return dict(families=families, volume=family_volume.tolist(), N=family_n.tolist(),
        graph=graph.tolist(), sister_exclusion_mask=mask.tolist(),
        moran=moran(graph, family_n), moran_excluding_original_sisters=moran(graph*mask, family_n))


def interaction(values):
    """(wave - no division) with feedback minus that contrast after withdrawal."""
    if any(v is None for v in values.values()): return None
    return float((values['on_division']-values['on_no_division'])-
                 (values['off_division']-values['off_no_division']))
