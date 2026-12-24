# Reporting correction before the moving panel

The initially launched moving runner was stopped before any path completed
after independent prelaunch review identified a reporting ambiguity. Individual
response-pair `passed` fields described raw effect-size checks, while the
study's aggregate gate already required separated accepted clocks. A reader
could nevertheless mistake a raw response pass for a clock-qualified result.
The correction adds explicit clock eligibility and clock-qualified pass fields;
it does not alter the registered physical setup, thresholds or aggregate gate.
No parameter or path was selected from its outcome.

The original attempt remains at
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-moving-v1/`.
At termination its first case `control_n64_dt4096` had reached time 13/4096;
its latest journal checkpoint was marked `accepted_unaudited`, so it is not
an accepted completed run. The journal still says `running` because the
process received SIGTERM, which bypassed the Python context manager; there is
no running producer for this terminated attempt. No result file was created.
The original runner is archived at
[moving_runner.py](../archive/study-launches/2026-11-15-rim-line-friction-interrupted/moving_runner.py),
SHA-256 `3ececfe8950bf7ffbf283d2e41943e6e17548c763e35f46807802fe17aa7db1a`.
The registered scientific protocol remains unchanged; the corrected attempt
uses a new output directory and re-executes the full prespecified panel.
