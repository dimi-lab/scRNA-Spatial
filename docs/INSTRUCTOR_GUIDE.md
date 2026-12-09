# Instructor guide

The supplied lecture provides a teaching sequence. The three R exercises implement the learning objectives on slides 9, 20, and 24. Slides 25–29 introduce spatial transcriptomics. An optional browsing exercise after Exercise 3 uses the supplied SP1 spatial report; it requires no new analysis or software installation.

| Teaching moment | Material | Discussion |
|---|---|---|
| Why single cells? / scale | `modules/scaling/` | Separate experimental profiles from reused model corpora. No fitted scaling law is provided. |
| How measurements arise | `modules/scrna-animation/` | Distinguish physical sorting, molecular tags, captured molecules, and reads. |
| Slide 9 | Exercise 1 | QC policies, library denominators, fixed-cell normalization comparison |
| Slide 20 | Exercise 2 | Coordinates, sample effects, confounding, sensitivity |
| Slide 24 | Exercise 3 | Signature evidence, label provenance, reference matching, gradients |
| Slides 25–29 | Optional SP1 spatial example | Browse one Visium section, connect embeddings to tissue, inspect QC/expression, and compare reference heatmaps. |
| Advanced-analysis teaser | `modules/klein-bottle/` | Local dimension versus ambient dimension; a crossing in the immersion is not a surface junction. This is a topology analogy, not the manifold inferred by UMAP. |

## Before class

1. Open each browser lesson and the optional SP1 report on the presentation computer. Site preview instructions for maintainers are in [Publishing](PUBLISHING.md).
2. Use an R environment to run each exercise's `run_all.R`. Install Exercise 2 dependencies before class. See the recorded versions in its README/provenance.
3. Compare outputs with the bundled reference results and run the package tests below.
4. Distribute the four direct exercise ZIP links from the home page. Exercises 1–3 include standalone prepared inputs and R code; Exercise 4 includes the SP1 browser report, prepared report exports, metadata, and HTML/JavaScript source. Students do not need to clone the repository or recompute earlier exercises.

## Handoffs

**Exercise 1 → 2.** Exercise 1 generates six primary-QC `log2(CPM + 1)` matrices under `output/normalized/`, plus `output/tables/exercise2_input_manifest.csv` and `exercise2_cell_metadata.csv`. Exercise 2 ships the accepted matrices under `data/normalized/`, preserving all 9,506 primary-QC cells. It does not switch to the optional doublet-removal branch. The shared feature set contains 16,041 genes.

**Exercise 2 → 3.** Exercise 2's export helper is `scripts/export_exercise3.R`. See its [handoff documentation](../exercises/exercise-2/README.md) and Exercise 3's [handoff record](../exercises/exercise-3/provenance/exercise2_handoff.md). Exercise 3 already includes the accepted six original normalized matrices, metadata, and coordinates. Gene-level checks use original normalized expression. Sample-adjusted expression does not replace it.

For a deliberate updated analysis, use the packaged export helpers and manifests, inspect the exact ID alignment, and update the downstream release together. Do not overwrite frozen inputs merely to make an earlier student's exploratory QC policy fit a later reference output.

## Interpretation to preserve

- Study A's barcode-level labels are paper-informed teaching reanalysis labels; original author assignments were not recovered. The lecture's request for original types was adapted in the supplied exercise.
- Exercise 2 uses transparent linear sample adjustment, rather than the lecture's Seurat/Harmony illustrations. Patient-associated structure can include biology.
- Study B supplies deposited annotations mapped to broad groups. They are not a gold standard for Study A. Automatic proposals remain proposals.
- The procedure animation's tissue, fluorescence, and five-cell molecular model are constructed and separate from the GEO cohorts.
- Preserve missing groups and genes as missing. Do not convert absence of evidence to zeros or validated identity.

## Optional spatial browsing exercise

Use [the SP1 browsing guide](../exercises/optional-spatial/README.md) after Exercise 3. The supplied report presents one section from GSE211956, with 2,884 retained spots and six expression clusters. It is a separate dataset from the Study A/Study B exercises and does not consume their outputs.

The suggested route moves from linked UMAP/t-SNE/tissue views to QC, normalization, gene overlays, and paired spatial/reference heatmaps. Students browse saved analyses; no rerun or installation is required. Treat spots as potentially mixed-cell measurements. Reference similarity does not establish pure cell types or tumour subclones, and SP1 has no matched single-cell donor in this reference.

The original HTML and companion note are preserved. The separate data pack and parent analysis archives mentioned in the note were not supplied; they are unnecessary for browsing and are not claimed to be bundled.

## Existing R checks

Run commands from the corresponding exercise directory. `run_all.R` already executes the core output checks shown below; function checks are additional.

```r
# Exercise 1: includes QC, heatmap, and handoff tests.
source("run_all.R")

# Exercise 2: full analysis and output checks, then focused function checks.
source("run_all.R")
source("tests/test_functions.R")

# Exercise 3: full analysis, result checks, heatmap checks, then function checks.
source("run_all.R")
source("tests/test_functions.R")
```

## Integration choices

The imported teaching code, data, and figures are unchanged. Three `.gitattributes` files have documented configuration overrides to preserve original bytes across Git checkouts; their originals are archived in `provenance/source-gitattributes/` and restored in the downloadable exercise ZIPs. Course-specific branding was removed from the three exercise READMEs, Exercise 3's notice, and its optional report template; the package checksum manifests were updated. Original versions of those files are archived in `provenance/source-package-documents/`. The neutral documentation is also included in exercise downloads.

New guides resolve renamed outer folders, while package READMEs retain original extraction-folder names. The supplied standalone Exercise 2 README differs from its original archive copy; both originals are retained in provenance records, and the neutral version derived from the archive remains beside the executable code. Animation component-source files mentioned in `scRNA_animation.md` were not supplied.

No instructor reference HTML for Exercises 1–3 was supplied. Existing optional report builders remain in the packages. This integration adds short browser-readable student guides, not replacement analytical reference reports.

