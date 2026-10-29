# Simulation data destination

From 16 October 2026, new simulation data—including histories, arrays, checkpoints, protocols and run logs—go under:

`/mnt/data4/Documents/Python/embryogenesis-simulation/output`

New study modules should use `embryo.output_paths.study_output(name)`; its default destination is this root's `studies/` subdirectory. `EMBRYO_SIMULATION_OUTPUT` is an explicit override. Register the resolved path in each launch record.

Historical results remain at their existing locations. In particular, `output/studies` still points to the older `/mnt/data/.../output/studies`; do not use that link for new studies. Do not relocate immutable inputs, rewrite historical protocols or change old runners silently. When reusing an old runner for a new protocol, pass its new output root explicitly and inspect the launch path. Manuscript, code and concise assessments remain in the repository. This change does not migrate existing data or delete any files.

The destination changed from `/mnt/data2` to `/mnt/data4` at the user’s request after the former drive became inaccessible. Historical registrations retain their original paths. The frozen equal-amount prerequisite is reproduced from intact accepted inputs on the older `/mnt/data` drive; this is a new computation, not recovery of inaccessible arrays.
