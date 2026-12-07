# Expected results from the accepted analysis

These tables and PNG figures are retained from the preceding accepted QC/normalization package. They are a reference for students and instructors, not a substitute for running the code. No HTML is included.

- `qc/`: seven QC figures, all-cell decisions, primary/optional masks, sample summaries, and explicit flag reasons.
- `heatmaps/`: five heatmap views and tables for the same 500 tumor-like + 500 non-tumor-like cells.

`run_all.R` writes a fresh set under `qc/output/` and `output/`. Compare numerical values and cell IDs, allowing for ordinary floating-point representation. Graphics may differ slightly with fonts or operating system. The standard replay does not regenerate teaching labels or doublet predictions.

Expected counts: 9,885 deposited; 379 primary exclusions; 9,506 primary retained; 8,292 retained under the optional additional predicted-doublet policy. No absent QC failures are simulated. The full-cohort normalized matrices are regenerated, not duplicated here.
