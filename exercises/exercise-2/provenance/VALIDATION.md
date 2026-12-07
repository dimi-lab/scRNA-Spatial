# Validation

The course archive was extracted into a fresh directory and `Rscript run_all.R` was executed with the recorded packages and two OpenBLAS threads. All 61 dataset/output checks passed. The metadata, 1,000-gene selection, six full-cohort coordinate matrices, four parameter-sensitivity coordinate matrices, diagnostic tables, and heatmap trees/data reproduced identically; maximum absolute embedding difference was zero.

Thirteen additional base-R function checks passed, including equivalence of the explicit correction to the installed intercept-only limma case (limma is an optional validation comparator, not a required student dependency). The short test script is in `tests/test_functions.R`.

The separate instructor HTML passed 58 static/content/archive checks and 22 simulated-interface checks covering selection, colors, paired cell identification, and baseline switches. This was not a full-browser layout certification. Generated PNGs were visually inspected. The student archive contains no HTML.

Input checksums are in the source manifest; full package hashes are in MANIFEST_SHA256.csv. The report/data archives were checked for ZIP integrity. Software-dependent numerical differences remain possible on other machines or package versions.
