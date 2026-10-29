# Audit source-record correction

The first audit stopped before any independent integrations. Its lookup keyed
snapshots by case and physical time, allowing the maintenance t=78 row to
overwrite the formation t=78 row. The physical fields match, but the logs have
different elapsed-time metadata (60 versus 0), so whole-record equality failed.

The corrected audit explicitly selects formation records through t=78 and
maintenance records afterward, matching the registered source selection. The
original audit source is retained beside this note. No production result,
physical state, tolerance, time horizon or scientific classification changed.
