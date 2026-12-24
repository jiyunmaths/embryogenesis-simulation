"""Check fixed-lineage retention and applied-dose records without running a simulation."""

import math

import pytest

from benchmarks.late_fgf4_half_dose import dose_summary, family_retention


def test_family_retention_tracks_both_daughters_after_a_split():
    rows = [
        dict(t=21.5, addresses=["0100", "0110", "1011"], labels=[-1, -1, 1], cls="IIT"),
        dict(t=22.0, addresses=["1011", "01000", "0110", "01001"], labels=[1, -1, -1, -1], cls="TIII"),
        dict(t=27.0, addresses=["01001", "0110", "01000", "1011"], labels=[-1, 0, -1, 1], cls="IIIT"),
    ]

    families = family_retention(rows, ["0100", "0110"])

    assert families["0100"]["all_gata6_at_end"]
    assert families["0100"]["all_gata6_throughout"]
    assert families["0100"]["endpoint_gata6"] == families["0100"]["endpoint_descendants"] == 2
    assert not families["0110"]["all_gata6_at_end"]
    assert not families["0110"]["all_gata6_throughout"]
    assert families["0110"]["endpoint_unresolved"] == families["0110"]["endpoint_descendants"] == 1


def test_family_retention_counts_a_temporary_loss_outside_the_icm():
    rows = [
        dict(t=21.5, addresses=["0100", "1110"], labels=[-1, 1], cls="IT"),
        dict(t=22.0, addresses=["01000", "1110", "01001"], labels=[-1, 1, 0], cls="ITT"),
        dict(t=27.0, addresses=["01001", "01000", "1110"], labels=[-1, -1, 1], cls="TIT"),
    ]

    family = family_retention(rows, ["0100"])["0100"]

    assert family["all_gata6_at_end"]
    assert not family["all_gata6_throughout"]
    assert family["endpoint_gata6"] == family["endpoint_descendants"] == 2
    assert family["endpoint_gata6_icm"] == 1


def test_family_retention_rejects_a_missing_descendant_family():
    rows = [
        dict(t=21.5, addresses=["0100", "1110"], labels=[-1, 1]),
        dict(t=22.0, addresses=["1110"], labels=[1]),
        dict(t=27.0, addresses=["01000", "01001", "1110"], labels=[-1, -1, 1]),
    ]

    with pytest.raises(ValueError):
        family_retention(rows, ["0100"])


def _dose_records(factor):
    return [dict(start=21.5 + i * .0625, stop=21.5 + (i + 1) * .0625,
                 factor=factor, production=2. * factor) for i in range(88)]


@pytest.mark.parametrize("wanted", [.5, 1.])
def test_dose_summary_covers_the_registered_grid(wanted):
    summary = dose_summary(_dose_records(wanted), wanted)

    assert summary["intervals"] == 88
    assert summary["factor"] == wanted
    assert math.isfinite(summary["production"]) and summary["production"] > 0


@pytest.mark.parametrize("field,value", [
    ("start", 21.625), ("stop", 21.625), ("factor", 1.),
    ("production", math.nan), ("production", math.inf), ("production", -.1),
])
def test_dose_summary_rejects_a_bad_interval(field, value):
    records = _dose_records(.5)
    records[0][field] = value

    with pytest.raises(ValueError):
        dose_summary(records, .5)


def test_dose_summary_rejects_a_missing_interval():
    records = _dose_records(.5)
    del records[44]

    with pytest.raises(ValueError):
        dose_summary(records, .5)
