"""Engineering checks for the prescribed shrinking-contact diagnostic.

These do not establish force-driven detachment or convergence of a moving mesh.
"""

import pytest

from benchmarks.curved_contact_collapse_probe import measure


@pytest.mark.parametrize('subdivisions', (12, 24, 48))
def test_shrinking_contact_area_and_quality_guard(subdivisions):
    larger = measure(subdivisions, 1e-3)
    smaller = measure(subdivisions, 1e-4)

    assert larger['resolved'] and smaller['resolved']
    assert 0 < smaller['contact_area'] < 0.12 * larger['contact_area']
    assert smaller['minimum_quality'] < 0.05 <= larger['minimum_quality']
    assert larger['compared_to_existing_guards']['quality'] is True
    assert smaller['compared_to_existing_guards']['quality'] is False
    assert smaller['minimum_area'] > 0
    assert smaller['minimum_edge'] > 0


@pytest.mark.parametrize('subdivisions', (12, 24, 48))
def test_exact_tangency_has_no_meshed_contact(subdivisions):
    result = measure(subdivisions, 0.)

    assert result['resolved'] is False
    assert 'contact_area' not in result
    assert 'compared_to_existing_guards' not in result
