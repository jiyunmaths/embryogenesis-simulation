# Independent-constraint and observation-provenance audit

Audit primary-source methods and the existing early calibration exports before
any further model fitting. Do not read the full Saiz 2016 outcome CSV, late
exports, or the new live-imaging MAT values. Public article findings are already
visible literature, not a blinded source; distinguish those from unopened local
held-out numerical outcomes. Do not send requests to authors.

Record: (1) which published model coefficients are measured versus assumed;
(2) assay conditions, species and reporter differences that prevent transfer of
kinetic rates; (3) data availability verified by repository inventory rather
than a possibly stale README; (4) whether the existing export identifies a
technical-noise distribution or fluorescence/concentration conversion.

On prepared early ICM rows only, report unique embryo counts and measurement
fields, known duplicate IDs and fractional cell identifiers. Recompute within-
embryo Spearman N/G associations using CH5.Avg/CH4.Avg and their ebLogCor
versions, both at start and endpoint. Quantify changes from the published depth
correction without selecting a preferred channel to improve model fit. Report
per-embryo changes and equal-embryo litter means; a change >0.05 is a descriptive
flag, not a new acceptance threshold or an estimate of technical noise. Do not
change the benchmark's corrected-channel targets or its author's labels.

Calculate the fitted time conversion: if t_model=k t_hours, the homogeneous
relaxation times are 1/k for N and tau_G/k, tau_F/k for G,F. Their homogeneous
half-times are ln(2) times these quantities. These are implications of the
assumed equations and fitted clock, not measured protein half-lives or total
response times under ongoing production. Never identify an endpoint conversion
window, reporter sampling interval, or ERK response time with tau_G.

Pin audit code, protocol and input hashes before execution. Validate rank
invariance to a common monotone transformation, sensitivity to a cell-specific
correction, and the time conversion on synthetic cases. Preserve originals.
No simulation or fitting follows automatically. Finish with an evidence table,
explicit unsupported parameters, and a concrete next data-qualification step.
