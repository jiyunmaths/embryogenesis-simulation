# Resume the interrupted finer reference confirmation

Authorized 30 October 2026 after the [partial review](fresh_regulatory_reference_confirmation_interim_review.md).
Rerun only the two missing Radau integrations, with two single-thread CPU
workers, on the unchanged refined geometry. Each starts from the original
zygote chemical state because the interrupted progress records do not save
restartable chemical states. Retain rtol=1e-13, concentration-scaled atol=1e-15,
maximum steps 0.01875/0.0046875, all native geometry knots and the t=0–24 window.

Before mutation, acquire the coordinator lock; verify the original protocol
hash, its 192 source/input pins, and the two completed BDF results. Preserve
all BDF files byte-for-byte. Archive the two incomplete Radau folders and stale
status under `interrupted-before-resume-2026-10-30` in the existing study root.
Record hashes of the archive, preserved results and resume sources in a
separate manifest without changing the original protocol or integration code.

Run the coordinator as a user service, independent of the chat tool session,
with a dedicated log and no automatic retries. After both integrations, collect
all 28 reference comparisons and run the existing independent saved-array audit,
including when a numerical comparison fails. Keep every original acceptance
limit and retain both earlier studies' failures. Do not queue a GPU or further
scientific experiment. The original stop rule remains: if confirmation fails,
investigate geometry-interval integration rather than automatically increasing
precision again.

Data remain under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-reference-confirmation`.
The separate resume launch record identifies the service, coordinator PID,
start time and log. This is continuation of the same registered numerical
test, not a new independent developmental history.
