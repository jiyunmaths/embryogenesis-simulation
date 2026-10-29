# Checkpoint replay: ancestry serialization recovery

The first replay stopped at physical time 258, before any new time step or
checkpoint, because the live observation represents ancestry pairs as Python
tuples while JSON loads the accepted pairs as lists. A direct dictionary
comparison therefore failed although all values agreed. An actual GPU initial
state diagnostic identified `ancestry` as the only differing key and confirmed
complete equality after JSON representation conversion.

Preserve the original protocol, source files, empty partial history and failure
logs. A separate recovery coordinator changes only the observation wrapper:
convert each ancestry pair to a list, retaining order and values. Every other
field, scalar and array remains unchanged and compared exactly. A focused test
confirms that a one-ULP scalar difference and reordered ancestry still fail.
No equation, solver, checkpoint implementation, source preparation, numerical
limit, snapshot schedule or simulation horizon changes.

The four-path replay and all restart checks from the
[original design](regulatory_checkpoint.md) run unchanged under
`regulatory-checkpoint/serialization-recovery` on data4. The new protocol pins
all original inputs and failure evidence plus this wrapper and its test.
No daughter-response assay is started automatically.

```bash
python archive/study-reviews/2026-10-29-regulatory-checkpoint/recovery.py prepare
python archive/study-reviews/2026-10-29-regulatory-checkpoint/recovery.py run
```
