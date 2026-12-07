# Executed validation

- Base-R extraction of B streamed all 32,847 deposited gene rows and retained the declared 87 rows with full-library denominators.
- All six A normalized RDS files have SHA-256 identity with the accepted Exercise 2 archive's files. Metadata and coordinate IDs are aligned without refitting.
- The complete analysis passed 40 numerical/input-output checks.
- Eleven focused checks tested exact identifier matching, unavailable features, equal patient weighting, explicit missingness, constant-vector correlation, and source-label mappings.
- A fresh extraction of the release candidate was run independently. All 46 compared result tables, data objects, and figures were byte-identical to the first complete run. The optional HTML rebuild was also byte-identical.
- The HTML passed 45 static/data/image checks. Its JavaScript parsed successfully and passed 24 interaction tests in a simulated DOM/canvas environment, including before/after/method switching, missing-gene display, subset selection, cell inspection, and metadata/plot-download actions. This is not a full-browser rendering certification.
- All 17 figure images were decoded successfully and a contact sheet plus representative full-size figures were visually inspected.

These are computational consistency checks, not validation of biological identities. A's inherited labels are teaching reanalysis labels. B's published annotations define a reference taxonomy, not a gold standard for A. The simple automatic classifier and illustrative thresholds are not a calibrated clinical tool.


## Version 1.1: side-by-side heatmaps

The earlier validation claims above describe the frozen version 1.0. This revision adds figures and exports without altering biological analyses.

- All 21 original input files are SHA-256 identical to the version 1.0 course archive.
- All 46 original data objects, result tables, and figure outputs are byte-identical after rerunning the revised workflow.
- The original 40 workflow checks and 11 function checks pass. Another 28 heatmap checks test aligned axes, exact means and detection percentages, joint scaling, partial coverage, missing groups, invariant rows and shared gene ordering.
- All 21 report images (17 original, four new) decode successfully. The four heatmaps were inspected at full size.
- Twenty-two HTML checks pass, including unchanged cell-explorer data and JavaScript, offline CSV download identity, no unresolved placeholders, shared panel sizes and default visibility.
- Twenty-seven new tab-control checks pass in a simulated DOM. This is not a full-browser rendering certification.
- A fresh extraction of the updated course ZIP reran successfully; all 63 compared output files and the rebuilt HTML were byte-identical.

Missing groups and partial gene coverage are preserved. A's labels remain teaching reanalysis labels, B's remain source-derived broad mappings, and no new cell identity or malignancy validation is claimed.
