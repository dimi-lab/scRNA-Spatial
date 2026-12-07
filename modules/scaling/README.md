# Single-cell transcriptomics, 2009-2026

Reproducible programmatic extension of the user-supplied two-part figure, with an evidence cutoff of **6 December 2026**. The original historical basis is Svensson, Vento-Tormo and Teichmann, *Nature Protocols* (2018), doi:10.1038/nprot.2017.149. The delivered figures are new Matplotlib drawings, not generative images or a pixel-level edit of the original.

## Start here

Open `index.html` locally to view both figures and search the complete source-linked data table. All figure and table content works offline; following external citations requires internet access.

- `figures/single_cell_scaling_2026_overview.{png,svg,pdf}`: 66 observations. Experimental study circles are separated from aggregated model-training diamonds and the CellGemma star.
- `figures/single_cell_scaling_2026_experimental.{png,svg,pdf}`: 61 experimental observations. CellGemma remains a contextual annotation, not a quantitative experimental point.
- PNGs are 7200 x 4050 pixels at 300 dpi. SVG text remains editable; PDFs are vector outputs. Preview PNGs are smaller.
- `data/plot_data.csv` is the complete plotting table. `data/sources.csv` resolves each semicolon-separated source ID to a citation, URL, DOI where available, evidence note, and access date.
- `figures/digitization_audit.png` overlays selected historical centers on a display-sized copy of the supplied figure. The original remains unchanged in `source/original_figure.webp`.

## Reproduce

Tested with Python 3.12.3 and the exact versions in `requirements.txt`.

```bash
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python build_data.py
python make_figure.py --variant all --dpi 300
python build_report.py
python -m unittest discover -s tests -v
```

After dependencies are installed, all commands run without network access. The generated CSV can also be plotted directly:

```bash
python make_figure.py --data data/plot_data.csv --variant overview --outdir figures --dpi 300
```

`build_data.py` is the canonical frozen input definition: it contains the historical center selections, axis calibration, curated observations, and source registry. It writes the human-readable raw-input snapshots and the merged plotting table. **Running it overwrites changes made directly to generated CSV/JSON files.** For a durable data update, edit the corresponding canonical record in `build_data.py`, add evidence to the source registry, and rebuild. For a one-off exploratory plot, supply a separately edited CSV with `--data`. Annotation locations are isolated in `LABELS` in `make_figure.py`; adding or changing data may require repositioning labels. Tests deliberately freeze the delivered observation counts and milestone values; update them intentionally when revising the snapshot.

## What is plotted, and what is not

The original y-axis described single cells in a study. CellGemma is a computational model, so its training corpus cannot be represented as another individual experiment without changing the meaning of that axis. The overview therefore uses the broader label **reported profiles per study or training corpus**, explicit marker categories, and an on-figure warning. The experimental companion preserves the narrower scientific comparison.

The reconstruction contains 52 historical marker centers and 14 sourced additions: nine experimental studies and five model-corpus records. The additions are Mouse Cell Atlas, mouse organogenesis, sci-Plex, human fetal atlas, genome-scale Perturb-seq, adult human brain, mouse prenatal atlas, PBMC cytokine atlas, Tahoe-100M, Geneformer, scGPT, scFoundation, C2S-Scale, and CellGemma. This is a selected milestone timeline, **not an exhaustive literature survey or a claim to include every record-setting study or model**.

There is no fitted growth curve, inferred exponential rate, artificial interpolation, projection, cumulative sum, or model-performance comparison. Count definitions differ across publications, including released versus retained profiles. The figure describes reported scale, not harmonized sequencing throughput, independent sample size, statistical power, assay quality, model quality, or clinical utility. A profile is not a patient or biological replicate. Model corpora may overlap with one another and with the experimental datasets; these counts must not be summed.

### CellGemma: important denominator qualification

The official Google DeepMind announcement is dated **1 December 2026** and reports training on **more than 564 million cell states**. The technical report's Methods M.2.1 describes the combined training collection as including **single-cell and bulk transcriptomic profiles**, and the model card explicitly includes bulk LINCS L1000. The plotted 564,000,000 is the threshold underlying the authors' headline, not a verified exact total of unique single cells. It is **not a pretraining-only count** and not the number of cells newly measured in one study. Accordingly, its category is `model_training_total_mixed` and its qualifier is `greater_than_headline`. Sources: S14, S14b, S14c.

The source PDF's parsed abstract and methods text were inspected. Remote screenshot retrieval failed; no table values or visual measurements from that PDF were used. The official HTML announcement and model card provide independent accessible support for the date, headline scale, and presence of bulk data. No complete third-party article or report is redistributed in this bundle.

### Tahoe-100M: publication date and filtering stage

The experimental point uses **100,648,790 released profiles**, as reported in the Arc Institute dataset README (S09b), at the **17 September 2026** journal issue date (S09). The dataset and preprint were already public in February 2025; the record preserves this earlier release separately and is plotted only once. The journal's data-availability description separately reports **95.6 million cells passing full filters**. Those are different denominators, not interchangeable counts. The main label explicitly says "released profiles". This figure is publication-version oriented, not a uniform earliest-public-availability timeline.

### Dates and count precision

`reference_date` records the cited publication or model-release date; `date_basis` names that convention for each record. Journal online, issue, preprint, and model-release dates are not silently treated as the same event. Earlier releases are retained in notes or `earlier_release`. A month-only date is placed at the calendar midpoint and remains labeled with month precision in the data; it is not an asserted publication day. Original historical x positions are retained as digitized positions rather than retrospectively replacing them with independently curated dates.

Counts preserve `greater_than`, `approximately`, `rounded_reported`, `exact_reported`, or `greater_than_headline` qualifiers. A threshold is plotted at its stated value and labeled with `>`; rounded and approximate numbers are not converted into exact observations. Labels may round an exact table value for readability (for example 2.06M); the CSV retains the source value. The PBMC atlas is a December 2025 preprint and its approximately 10M count is not claimed to be exact. Geneformer's original 2023 corpus is used, not a later update. Sources and count definitions are row-specific.

## Historical digitization

The original supplementary numerical spreadsheet could not be retrieved. The historical portion is therefore a **transparent image reconstruction**, not recovered original study-level data. All marker centers, including unnamed background circles, were selected visually. Unlabeled markers were not assigned invented study identities. Closely overlapping visible rings were retained separately where distinguishable; this remains a manual reconstruction rather than independently validated exhaustive recovery.

The native supplied image is **2048 x 986 pixels**. Measurements were made in its **1792 x 862 display-sized working frame**. Both tick positions and marker centers use that same frame. `calibration.json` records native and working dimensions; the audit resizes the original to the working frame before overlaying centers. This distinction is necessary to reproduce the audit correctly.

Nine x-axis tick centers (2009-2017) calibrate an affine pixel-to-year mapping. Seven y-axis tick centers (1 to 1,000,000) calibrate an affine pixel-to-log10(count) mapping. Least-squares fits are calculated with NumPy; the resulting coefficients are saved. Each count is reconstructed by exponentiating the calibrated log10 height. No OCR is used. Noninteger counts are intentional digitization estimates, not literal fractional cells.

The historical count bounds correspond to a stated **plus/minus 2.5 working-frame pixel** center uncertainty. These are illustrative digitization bounds, **not statistical confidence intervals**, and they are not shown as error bars. Label identities and early technology references are inherited from the supplied figure rather than independently re-adjudicated against every early paper. The data cannot support a formal time-trend analysis without replacing approximate/unknown historical records and harmonizing the later count definitions.

## Plotting and reproducibility details

The upper strip retains the original technology progression with newly drawn vector schematics, then adds large atlases/screens and computational model reuse. It is a conceptual strip, not a time-scaled axis or a claim that computational models are experimental capture technologies. Each output uses one quantitative chart axis. Default Matplotlib color cycling is used; shapes and hollow/filled markers also distinguish categories. There is no color-dependent interpretation requirement.

SVG text is preserved as text. PDF fonts are embedded by Matplotlib; no standalone font files are distributed. SVG identifiers and SVG/PDF creation metadata are fixed to the snapshot to reduce nondeterminism. Pixel rendering can still vary across Matplotlib, font, operating-system, and rasterizer versions. The pinned environment and output hashes identify the delivered render; byte-identical cross-platform rendering is not promised.

`manifest.json` contains runtime versions, input/output checksums, observation counts, and provenance notes. `tests/test_reproducibility.py` checks unique IDs, counts, chronology, source resolution, coordinate recalculation, native/working dimensions, the CellGemma category, the Tahoe denominator note, date precision, output dimensions, SVG text, label bounding-box overlaps, and manifest hashes. These are deterministic consistency/regression checks, not external scientific validation. The exported figures and digitization overlay were also visually inspected.

## File guide

| File | Purpose |
|---|---|
| `build_data.py` | Canonical frozen records, source registry, and digitization reconstruction |
| `make_figure.py` | Offline Matplotlib drawing and export |
| `build_report.py` | Offline searchable HTML and reproducibility manifest |
| `requirements.txt` | Exact plotting dependency versions |
| `data/plot_data.csv` | All plotted observations, units, qualifiers, dates, definitions, and source IDs |
| `data/historical_pixels.csv` | Historical manual center selections |
| `data/calibration.json` | Coordinate frames, axis calibration, and digitization assumptions |
| `data/curated_records.json` | Curated later observations before derived date fields |
| `data/sources.csv` | Citation and evidence registry |
| `figures/*_render_qc.json` | Point counts and annotation overlap checks |
| `source/original_figure.webp` | Original user-supplied source image, unchanged |
| `tests/test_reproducibility.py` | Reproducibility and scope regression checks |
| `manifest.json` | Snapshot provenance and SHA-256 checksums |

## Reuse and attribution

The new code, data curation, and programmatic schematics are supplied for modification and reuse. Cite the original historical figure and the primary sources corresponding to any reused observations. The user-supplied original image remains subject to its original copyright; its inclusion for reconstruction does not grant new rights to republish that artwork. The newly generated overview should not be captioned as an unmodified original figure.
