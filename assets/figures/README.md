# Home-page figure provenance

Scientific figure previews derive from the supplied saved reference results, not newly executed R analyses. Their resizing preserves the full figure extent; no panels, data points, axes, or annotations were removed. The two animation teasers are cropped screenshots captured from the actual running browser lessons.

| Preview | Supplied source | Transformation |
|---|---|---|
| `scaling-overview.png` | `modules/scaling/figures/single_cell_scaling_2026_overview_preview.png` | Reduced to 1,800 pixels wide |
| `exercise-1-qc.png` | `exercises/exercise-1/expected_results/qc/figures/04_before_after.png` | RGB PNG; original extent |
| `exercise-1-normalization.png` | `exercises/exercise-1/expected_results/heatmaps/figures/03_after_fixed_order.png` | Reduced to 1,800 pixels wide |
| `exercise-2-pca.png` | `exercises/exercise-2/expected_results/figures/pca_before_patient.png` and `pca_after_patient.png` | Two full figures reduced into labeled before/after panels; separate axes retained |
| `exercise-3-signatures.png` | `exercises/exercise-3/reference/figures/heatmaps_AB_mean.png` | Reduced to 1,800 pixels wide |
| `exercise-3-markers.png` | `exercises/exercise-3/reference/figures/gene_EPCAM.png` | RGB PNG; original extent |
| `scrna-animation-teaser.jpg` | `modules/scrna-animation/index.html`, chapter 04, whole-droplet view | Browser screenshot cropped to the rendered scene |
| `klein-bottle-teaser.jpg` | `modules/klein-bottle/index.html`, rotated overview with controls hidden | Browser screenshot cropped to the main surface |
| `spatial-sp1-overview.jpg` | Embedded image with alt text `SP1 original H and E tissue cluster map` in `exercises/optional-spatial/GSE211956_SP1_teaching_report.html` | Base64-decoded original JPEG bytes; no resizing, cropping, or analysis |

The GitHub README links previews to their original full-resolution figures. The browser course guides also provide the source figures. Scientific definitions, label provenance, and caveats remain in each exercise's README.

The teaser images link to their respective animation or guide. Full browser captures are retained under `source-captures/`; `animation-screenshots.json` records the module hashes, capture states, crop rectangles, and output hashes. The screenshots were cropped and JPEG encoded without changing scene content.

