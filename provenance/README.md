# Integration provenance

The source materials were supplied by the course instructor and imported on December 7, 2026. Their embedded editor instructions were treated as source documentation; the integration scope was the user's request to prepare a local GitHub repository with six teaching components and key exercise figures.

`import-manifest.json` records supplied entries: original relative path, source archive/member or supplied filename, byte count, and SHA-256. It is the baseline record, rather than a claim that historical analyses were rerun during this integration.

`repository-overrides.json` records changes to Git configuration and course-specific documentation. The original exercise `.gitattributes` rules would normalize CRLF CSVs to LF, invalidating supplied source and package hashes after a checkout. A final `* -text` rule disables newline conversion. Their original bytes are archived under `source-gitattributes/`, and the site builder restores those configuration originals in downloadable exercise ZIPs.

The user requested reusable course/training materials without the original course identifier. The three exercise READMEs, Exercise 3's notice, and its optional report template use neutral naming; their package checksum manifests were updated. The original five documents and three checksum manifests are preserved under `source-package-documents/`. These documentation changes are included in downloads. Analysis code, data, and reference figures remain unchanged.

The separately supplied READMEs are preserved in `source-readmes/`. Exercise 1 and Exercise 3 match their original archive copies; Exercise 2's standalone README differs. The active Exercise 2 README derives from its archive copy, while both originals are retained for comparison.

The two supplied Klein bottle HTML files have identical SHA-256 hashes. A single copy is retained as `modules/klein-bottle/index.html`.

The supplied scRNA animation HTML is preserved as `modules/scrna-animation/index.html`. Its Markdown preservation record mentions separately extracted component sources and prior validation screenshots, but those files were not supplied. This repository does not claim to include them. No exercise instructor-reference HTML was supplied either; optional report builders already in the archives remain available.

New files comprise the repository README/home page, browser exercise guides, course documentation, traceable reduced figure previews, integration scripts, notices, Git configuration, and GitHub workflows. Figure provenance is in `assets/figures/README.md`; current preparation checks are in `docs/VALIDATION.md`.

The optional SP1 spatial browsing example was added from two later-supplied files: `GSE211956_SP1_teaching_report (1).html` and `SP1_report (1).md`. Their bytes are preserved under `exercises/optional-spatial/`, with filenames aligned to the companion note's existing report link. The home-page tissue preview is decoded directly from an embedded JPEG in the report. A short browsing guide and site navigation were added; no analysis, annotation, embedding, or QC result was recomputed. The note's separately mentioned data pack and parent analysis archives were not supplied.

The lecture PDF was subsequently replaced with the supplied 51-page main-and-supplementary presentation. Its canonical repository path is unchanged, so existing lecture URLs and Exercise 1–3 page anchors still work. `import-manifest.json` records the current supplied PDF; `lecture-revisions.json` preserves the superseded import record, its Git revision, and the replacement's source hash. The prior PDF remains available in Git history.

Four standalone student ZIPs are defined in `assets/downloads.json` and built by `scripts/build_downloads.py`. The first three retain the existing exercise payloads. The fourth packages the original SP1 report and note with a portable start page, exports of the report's embedded data/metadata, and extracted JavaScript/CSS source. The source report remains unchanged; no analytical values are recalculated. The generated bundle manifest and the fourth ZIP's own checksum manifest document the distributed files.
