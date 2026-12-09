# Exercise 4 optional spatial transcriptomics example

**[Download Exercise 4 ZIP — report, prepared data/metadata, and source (10 MB)](https://github.com/dimi-lab/scRNA-Spatial/releases/download/course-downloads-v1/exercise-4-spatial.zip)**

Extract all files, then double-click **START_HERE.html**. No Git account, cloning, or installation is required.

[HTML report](GSE211956_SP1_teaching_report.html) · [Sample and methods notes](SP1_report.md)

Browse **SP1**, one ovarian cancer section measured with **10x Genomics Visium** in **GSE211956**. The supplied report brings together H&E tissue, spatial spots, QC, normalization, UMAP/t-SNE, and comparisons with a single-cell reference. It reports **2,884 retained spots and six expression clusters**.

This is an optional browsing exercise after Exercise 3. No R, Python, installation, or analysis run is required. It uses a separate dataset from Exercises 1–3.

## Open the report

Download the ZIP above, extract all files, and open `START_HERE.html`. It links directly to the self-contained interactive report. The ZIP also includes prepared data and metadata exported from that report and its readable HTML/JavaScript source.

The report includes its images, data for the interactive views, and JavaScript. Browsing works offline; following its external references requires internet access.

## Suggested browsing route

1. **Compare the same spots in different views.** Start with UMAP, t-SNE, and tissue side by side. Select a cluster or spot and inspect where it appears in each view. Switch t-SNE perplexity between 30 and 50.
2. **Inspect the tissue map.** Use the explorer to switch between expression clusters, QC, library size, detected genes, mitochondrial fraction, and a selected gene. Toggle the H&E image and excluded spots.
3. **Review QC and normalization.** Examine retained and excluded spots and compare the normalization displays. Notice how a spatial map adds context to a distribution plot.
4. **Browse the paired heatmaps.** Compare SP1 expression clusters with the supplied single-cell reference. Switch between relative gene patterns and normalized abundance.

Questions to discuss: Does a group that separates in an embedding occupy a distinct tissue region? Does a gene pattern align with the cluster map? What evidence would be needed to assign a cell type to a mixed-cell spot?

[![SP1 expression clusters over the supplied H&E tissue image](../../assets/figures/spatial-sp1-overview.jpg)](GSE211956_SP1_teaching_report.html)

The preview is extracted unchanged from the supplied report. Cluster colors show teaching-analysis expression clusters, not validated cell types or tumour subclones.

## Interpretation and source

Visium spots can contain multiple cells. The report does not perform cell-type deconvolution, batch correction, or independent cell-type validation. Its reference comparisons do not establish pure cell identities; SP1 has no matched single-cell donor in that reference.

Source study: Denisenko et al. (2024), *Spatial transcriptomics reveals discrete tumour microenvironments and autocrine loops within ovarian cancer subclones*, Nature Communications 15:2860. [DOI](https://doi.org/10.1038/s41467-024-47271-y). Spatial sample: GSM6506110, SP1 / P1, in GSE211956. Full source details and analysis context are in [SP1_report.md](SP1_report.md).

Only the standalone report and its companion note were supplied for this addition. The note refers to a separate data pack and parent analysis archives; those are not included or required for this browsing exercise. No values, QC decisions, clusters, or embeddings were recomputed during integration.
