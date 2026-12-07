# SP1: ovarian cancer spatial transcriptomics teaching example

**Companion report:** [GSE211956_SP1_teaching_report.html](GSE211956_SP1_teaching_report.html)  
**Analysis date:** December 6, 2026

This teaching example examines one spatial section through QC, normalization, tissue overlays, UMAP, t-SNE, cluster statistics, and paired spatial-versus-single-cell expression heatmaps. It is a presentation subset of our eight-section analysis; SP1's expression values, QC decisions, clusters, and embeddings were not recomputed for the subset.

## Original study and tissue source

**Denisenko E, et al. (2024).** *Spatial transcriptomics reveals discrete tumour microenvironments and autocrine loops within ovarian cancer subclones.* **Nature Communications 15:2860.** [DOI: 10.1038/s41467-024-47271-y](https://doi.org/10.1038/s41467-024-47271-y) | [Open-access article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10991508/).

Both the spatial data and scRNA-seq reference come from **[GEO GSE211956](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE211956)**. The study profiled human high-grade serous ovarian carcinoma. Tumours were collected from ovarian sites at interval debulking surgery after neoadjuvant chemotherapy. **SP1 corresponds to patient P1**, classified in the publication as a poor chemotherapy responder (CRS1); the GEO sample title is `Visium sample poor_response_P1`.

## Spatial sample: SP1

**Accession:** [GSM6506110](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6506110). **Assay:** 10x Genomics Visium.

The analysis starts from deposited processed counts, not FASTQ reads. Original GEO processing used Space Ranger 1.0.0 and the GRCh38-3.0.0 reference. The [SP1 supplementary-file directory](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6506nnn/GSM6506110/suppl/) supplies:

```text
GSM6506110_SP1_matrix.mtx.gz
GSM6506110_SP1_barcodes.tsv.gz
GSM6506110_SP1_features.tsv.gz
GSM6506110_SP1_spatial.zip
```

These provide gene counts, spot barcodes, gene identifiers, spatial coordinates, image scale factors, and tissue images. The report's H&E backgrounds derive from these original image assets.

**Teaching-analysis results:** 33,538 input gene rows; 2,940 imported spots; **2,884 retained spots (98.10%)**; 56 excluded spots; 17,484 genes retained after the section-specific detection filter; **six expression clusters**. These are results of our workflow, not a claim to reproduce the paper's cluster assignments. Numerical records are in `SP1_teaching/results/SP1_sample_summary.csv` in the companion data pack.

## Single-cell RNA-seq reference

The reference comprises the same study's five deposited **10x Chromium Single Cell 3′ v2** ovarian-tumour libraries. The count files are already post-filtering; no additional single-cell exclusions were applied in our comparison.

| Library | GEO accession | Barcode-matched annotated cells |
|---|---|---:|
| Y2 | [GSM6506105](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6506105) | 328 |
| Y3 | [GSM6506106](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6506106) | 6,384 |
| Y5 | [GSM6506107](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6506107) | 7,588 |
| MJ10 | [GSM6506108](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6506108) | 426 |
| MJ11 | [GSM6506109](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6506109) | 1,956 |
| **Total** | | **16,682** |

Source count filenames follow `GSM<accession>_counts_<library>.txt.gz`, for example `GSM6506105_counts_Y2.txt.gz`. Cell counts above are documented in `SP1_teaching/results/reference_sample_summary.csv`.

The **12 author-provided cell-type labels** were matched to cell barcodes using **[Supplementary Data 11](https://pmc.ncbi.nlm.nih.gov/articles/instance/10991508/bin/41467_2024_47271_MOESM14_ESM.xlsx)** (`41467_2024_47271_MOESM14_ESM.xlsx`). Patient/sample relationships come from **[Supplementary Data 1](https://pmc.ncbi.nlm.nih.gov/articles/instance/10991508/bin/41467_2024_47271_MOESM4_ESM.xlsx)** (`41467_2024_47271_MOESM4_ESM.xlsx`). **SP1 has no matched single-cell donor in this reference.** Reference profiles equally weight eligible donors, requiring at least 10 cells per donor/type.

## Processing and interpretation

Our spatial workflow used `scuttle::perCellQCMetrics` and `scuttle::logNormCounts`. Primary spot thresholds were at least 1,000 UMIs, at least 400 detected genes, and at most 30% mitochondrial counts, with valid on-tissue coordinates. Genes required detection in at least 10 retained spots. Downstream analysis used 2,000 highly variable genes, 30 principal components, shared-nearest-neighbor clustering, UMAP, and t-SNE at perplexities 30 and 50.

Paired heatmaps compare `log2(1 + mean counts per 10,000)` and relative gene patterns. Pattern scaling remains inherited from the parent analysis: 47 spatial cluster profiles and, separately, 12 reference profiles; only SP1's six spatial columns are displayed.

**No batch correction, cell-type deconvolution, or independent cell-type validation was performed.** Mixed-cell spots and reference similarity do not establish pure cell types or tumour subclones. UMAP/t-SNE separation is descriptive, not biological validation.

## Files and attribution

Place this note beside the HTML report; open the HTML locally for offline interaction. `GSE211956_SP1_teaching_data_pack.zip` contains figures, numerical tables, and provenance, including `SP1_teaching/results/subset_provenance.json`; it does not contain the full original count matrix or processed R object. Parent analysis archives contain the original workflows and download manifests.

Credit Denisenko and colleagues for the source data, annotations, and tissue images. Their article is [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), subject to its stated third-party exceptions. The teaching report contains derived analyses and image overlays; this note does not relicense the original deposited data or third-party materials.
