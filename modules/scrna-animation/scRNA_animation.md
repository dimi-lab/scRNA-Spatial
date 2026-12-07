---
title: "scRNA animation: tissue architecture, FACS, GEMs, and molecular identity"
module_id: scrna-animation
module_record_version: "1.0.0"
accepted_lesson_version: "V10"
status: accepted-design-baseline
preserved_on: "2026-12-06"
entry_point: index.html
format: "Markdown module record plus executable HTML"
runtime: "Native WebGL 2, JavaScript, HTML, CSS"
external_runtime_dependencies: false
intended_use: "Combine with other modules in a future educational GitHub repository"
scientific_scope: "Illustrative teaching simulation; not patient data or a diagnostic tool"
canonical_html_sha256: "120ecf5013c1d4221a54e6d30a4082c9ec2a3702a5947c9a8b09be7ae13905a6"
---

# scRNA animation

## 1. What is preserved

This document records the user-accepted **V10** version of **Within the droplet**, an interactive 3D introduction to single-cell RNA sequencing. The accepted version is a preservation baseline for later educational integration, not a request for another visual redesign and not a claim of scientific validation.

**[Open the preserved animation](index.html)**

The working artifact is `index.html`. Markdown documents the module but does not itself execute the animation. The accompanying package preserves the executable HTML unchanged, its editable source parts, preview images, and the existing validation record. The HTML includes its JavaScript, CSS, constructed tissue geometry, and embedded reference image. No CDN, external JavaScript library, package installation, or network connection is needed to run the lesson; external reading links naturally require internet access.

The preserved HTML is byte-identical to:

```text
scrna_3d_interactive_lesson_v10_integrated_ovarian_tissue.html
SHA-256: 120ecf5013c1d4221a54e6d30a4082c9ec2a3702a5947c9a8b09be7ae13905a6
```

## 2. Accepted design: keep these decisions

- Start with tissue architecture and the biological question before introducing isolated cells, barcodes, or beads. Build curiosity about which cells produced which RNAs.
- Preserve the original mucosal-wall example: mucosa, supporting connective tissue/submucosa, and smooth muscle have different anatomical forms, not colored planes of identical spheres.
- Preserve the V10 ovarian example as one integrated tissue: branching and merging epithelial folds, stromal cores, confluent epithelial regions, irregular intervening spaces, crowded nuclear profiles, and an embedded vessel. Do not revert to cell clusters sitting on a rectangular platform.
- Maintain a genuine orbitable 3D scene with meshes, depth, lighting, camera movement, meaningful animation, play/pause, timeline scrubbing, and clickable explanations. Do not replace this with a static rendering or a flat slideshow.
- Keep the opening visually restrained. Labels are optional in the ovarian scene; close-ups should center the intended region instead of leaving a large empty background.
- Introduce five examples in their tissue context, then animate separation/enlargement. Explain the distinction between architecture, cell-associated RNA, surface-protein signals, and sequence labels.
- Treat a GEM as an explorable reaction world: the oil/water interface, aqueous volume, cell, bead, capture oligos, and reverse-transcription reagents have different roles.
- Preserve the **continuous** GEM reaction sequence: cell lysis, bead dissolution/primer release, RNA capture, and cDNA synthesis belong to one animation sequence, not disconnected chapter-sized demonstrations.
- Retain cells A, B, C, D, and E throughout the molecular example. Cell identity, cell barcode, UMI, gene identity, and PCR copy identity must remain distinguishable.
- Preserve the added FACS chapter and its emphasis on how quality filters and marker gates change the selected population.

## 3. Learning sequence and chapter map

The visible chapter order is not the numerical order of the underlying JavaScript scene IDs. Preserve this mapping when linking or integrating chapters.

| Display order | Runtime scene ID | Chapter | Teaching purpose |
|---|---:|---|---|
| 01 | 0 | Anatomical tissue opening and X/Y matrices | Start with organized tissue, zoom to a region, introduce five cells, and contrast pooled versus cell-resolved information. |
| 02 | 8 | Ovarian tumor architecture | Inspect an integrated tumor/stroma scene in 3D or section-like view before separating representative cells. |
| 03 | 9 | FACS single-cell sorting | Follow measurement, quality gates, marker selection, droplet charge/deflection, and collection. |
| 04 | 1 | Enter a GEM world | Explore what is inside a GEM and why temporary isolation matters. |
| 05 | 2 | 3D microfluidic flow | Follow cells and beads into separate idealized productive droplets. |
| 06 | 3 | GEMs → capture → cDNA | Watch one continuous sequence from cell lysis and oligo release through capture and reverse transcription. |
| 07 | 4 | Break and pool | Remove physical compartments after molecular identity has been encoded. |
| 08 | 5 | PCR and library preparation | Separate amplification of tagged DNA from the number of original captured molecules. |
| 09 | 6 | Read, sort, deduplicate | Use the cell barcode, gene assignment, and UMI to interpret sequencing records. |
| 10 | 7 | Count matrix | Return to the gene-by-cell molecular-count example. |

Runtime order:

```javascript
[0, 8, 9, 1, 2, 3, 4, 5, 6, 7]
```

## 4. The accepted ovarian tissue example

The rebuilt ovarian chapter is a **serous-carcinoma-inspired, constructed shallow 3D tissue cutaway**. It replaces the earlier freestanding cell clusters and stromal platform with interdigitating epithelial and stromal geometry. The construction includes irregular epithelial folds, variable epithelial thickness, merging/confluent areas, pink stromal cores and connective tissue, irregular spaces, varied nuclear profiles, and a narrow vessel embedded in stroma.

The chapter supports a whole-tissue view, a top-down section-like view, adjustable illustrative depth, optional labels, focused architectural regions, focused cell examples, and an animation in which five examples enlarge and leave the tissue.

![Accepted ovarian cutaway](images/ovarian-overview.png)

![Section-like comparison view](images/ovarian-section.png)

The user-provided histology reference is embedded **unchanged** inside an expandable comparison panel. It supplies visual guidance about irregular cellular profiles, pink tissue regions, and pale intervening spaces. It has not been assigned a subtype diagnosis, segmented into cell types, or reconstructed in three dimensions. The modeled depth, out-of-plane connections, exact cell positions, identities, marker values, and dissociation trajectories are invented for teaching. Do not describe the model as a patient-specific digital twin or a validated tissue reconstruction.

The five ovarian examples are two epithelial examples with different **assigned** EpCAM levels, a stromal example, an immune example, and an endothelial example. H&E-like appearance does not establish their FACS-marker values. These examples are separate from the original A–E transcript-count model below.

## 5. FACS: what the animation does and does not establish

The preserved FACS chapter shows dissociation/surface labeling, hydrodynamic focusing, laser interrogation and light detection, quality and marker gates, the delay to droplet breakoff, charging/deflection of selected droplets, and collection into separate wells or an enriched tube.

Controls allow the learner to change the candidate population, adjust a teaching marker threshold, toggle nonviable-event and doublet exclusion, inspect a plotted synthetic event, follow an event in 3D, and choose well versus tube collection.

### Constructed input events

There are **38 deterministic synthetic events**: 30 viable singlets, 3 nonviable events, 3 doublets, and 2 debris events. The viable singlets are distributed equally across six constructed classes: EpCAM-high epithelial-like, EpCAM-low epithelial-like, fibroblast-like, T-cell-like, myeloid-like, and endothelial-like. These are teaching labels, not measured population frequencies or identities inferred by the gates.

At the default teaching thresholds with live/singlet filters enabled, the accepted logic yields:

| Candidate gate | Eligible synthetic events |
|---|---:|
| All viable singlets | 30 |
| EpCAM-positive epithelial enrichment | 5 |
| CD45-positive leukocytes | 10 |
| CD45-positive / CD3-positive T-cell enrichment | 5 |
| CD31-positive endothelial enrichment with exclusions | 5 |
| FAP-positive stromal enrichment with exclusions | 4 |

The EpCAM-low epithelial examples and one FAP-low fibroblast example deliberately illustrate selection loss. Eligibility changes with the controls; these counts are not experimental recovery, purity, or accuracy estimates. The gates act on displayed synthetic signals and quality flags, not on the hidden class labels.

### Distinctions that must remain explicit

**Fluorescent antibody label ≠ RNA abundance ≠ DNA cell barcode.** Protein-marker enrichment is not proof of malignancy or a complete cell identity. A broad CD45 gate includes more than T cells. Candidate fibroblast/CAF and endothelial gates require appropriate interpretation; these are not validated universal panels.

**FACS free-stream droplet ≠ GEM.** In the conventional electrostatic-sorter model, a selected droplet is charged and deflected. It is not an oil-isolated GEM and contains no barcoded gel bead.

**One event per well ≠ guaranteed one viable cell.** Doublet discrimination, viability, deposition, and recovery matter. An illustrative index-sort record links fluorescence to a well address; the address is not a GEM barcode.

**Tube enrichment and plate sorting are different paths.** Separate wells require a compatible plate-based RNA workflow. An enriched tube may, when appropriate, become input to a droplet assay. FACS is not required before every scRNA-seq experiment. Ovarian/FACS event IDs are not silently transferred into the original A–E RNA count matrix.

Real panels require controls, compensation or spectral unmixing where appropriate, and validation. The replay supplies no instrument settings, validated cutoffs, or experimental protocol.

## 6. The original five-cell molecular model

The preserved idealized subset contains two genes, X and Y, and five cells. The sequence strings are short teaching identifiers, not a specification for commercial barcode or UMI lengths.

| Gene / identifier | Cell A | Cell B | Cell C | Cell D | Cell E |
|---|---:|---:|---:|---:|---:|
| Gene X originals | 3 | 1 | 2 | 4 | 0 |
| Gene Y originals | 1 | 3 | 2 | 0 | 4 |
| Total selected originals | 4 | 4 | 4 | 4 | 4 |
| Default cell barcode | ACGA | TGCT | GATC | CTAG | TACC |

A pooled total for this subset is X = 10 and Y = 10; that total alone does not recover the per-cell distribution. The opening also contains a larger constructed tissue and scope-switching comparison. Do not conflate the five-cell subset with the entire tissue or imply that pooling determines the unique underlying single-cell matrix.

The primary molecular distinctions are:

- A bead supplies a pool of primers that share a cell barcode while carrying varied UMIs.
- The common handle, cell barcode, UMI, and poly(dT) segment are parts of one DNA capture oligo. The entire capture oligo functions as the reverse-transcription primer; the handle is not the initial RNA-binding segment.
- Poly(dT) anneals to the RNA poly(A) tail. Reverse transcriptase extends the primer into transcript-derived cDNA that remains connected to the preexisting tags.
- Bead dissolution releases primers without erasing their sequence information. The intact droplet maintains local association during early labeling.
- Pooling after successful labeling retains encoded provenance; simply sharing a droplet has not yet chemically labeled an RNA.
- PCR makes descendants of tagged cDNA, not additional independent captured RNAs. Read counts and original molecule counts are different.
- The same UMI may occur in different cells or gene contexts. The teaching example must not imply global UMI uniqueness.
- Productive one-cell/one-bead droplets are idealized examples. Real empty droplets, multiplets, capture losses, and barcode collisions are not eliminated by the visualization.

Existing scenario controls include a bead-assignment change and a missed-capture example. Preserve these as demonstrations, not calibrated estimates of experimental error.

## 7. How to run and later integrate

### Open locally

Open `index.html` in a desktop browser with WebGL 2 enabled. If a browser restricts local-file behavior, serve the folder using any static HTTP server. No build is required for the preserved HTML.

### Suggested future repository layout

```text
educational-repository/
  README.md
  modules/
    scrna-animation/
      README.md
      scRNA_animation.md
      index.html
      manifest.json
      SHA256SUMS
      images/
      source/
      validation/
```

Keep the module as its own page initially. This avoids collisions between its global DOM IDs, styles, controls, and WebGL state and those of other educational modules. A repository landing page can link to it. Do not concatenate its HTML directly into another interactive module without scoping IDs, styles, state, and event listeners.

An optional iframe embedding pattern is:

```html
<iframe
  src="modules/scrna-animation/index.html"
  title="Interactive scRNA-seq: tissue, sorting, and molecular identity"
  style="width:100%; height:1100px; border:0;"
  loading="lazy">
</iframe>
```

The iframe height is an initial layout choice, not an automatically resizing integration. Test navigation, scrolling, WebGL availability, and mobile behavior in the actual host site. Static hosting can serve the HTML; GitHub's Markdown renderer will not execute the lesson inside this `.md` file. Publishing or configuring a GitHub repository/Pages site is future work and has not been performed by this preservation step.

### Editable source and reproducible assembly

`source/glossary.js`, `source/engine.js`, `source/app.js`, `source/styles.css`, and `source/index.template.html` are preserved editable components extracted from the accepted artifact. The large constructed ovarian geometry remains embedded in `app.js`, and the unchanged reference image remains embedded in the template. No separate mesh fetch is required.

The portable builder uses only the Python standard library:

```bash
python source/build.py
```

It reconstructs `index.html`. To avoid overwriting the accepted baseline during experiments:

```bash
python source/build.py --output candidate.html
```

A future refactor may split geometry from behavior or make each chapter a component. Such changes are not included in the accepted baseline and should be regression-tested separately.

### Existing developer inspection hooks

The baseline exposes `window.lab3D` for inspection:

```javascript
window.lab3D.status();       // Current scene, camera, model and sorting state.
window.lab3D.seek(8, 0);     // Ovarian scene; normalized chapter progress 0..1.
window.lab3D.settle();       // Settle camera and render.
window.lab3D.pause();
```

These are baseline debugging helpers, not a promised stable cross-module API. Confirm their implementation before extending or relying on them.

## 8. Preservation and validation boundaries

The package records the prior V10 validation report without upgrading its claims. That report documents JavaScript runtime checks using a Node DOM/WebGL API harness, finite scene geometry, FACS eligibility counts, chapter routing, ovarian focus/depth/section controls, and exact preservation of identified older scene functions. It also records seven exported frames rendered with the lesson geometry and shaders using Mesa EGL and a 24-bit depth buffer, with no OpenGL errors reported.

**A full browser-layout/cross-browser usability test was not performed by that validation.** The screenshots are native geometry/shader previews, not proof of a tested final browser layout. The saved JSON report may mention development intermediates that are not distributed here. The report is provenance, not an independently reproducible test suite.

This preservation step confirms the executable HTML hash, keeps the embedded user-reference bytes unchanged, verifies source assembly against the accepted HTML, and includes `SHA256SUMS` for the packaged files. Future modifications should be issued as a new version rather than silently replacing the accepted V10 baseline.

Before a future public release, check the integrated site in an actual browser, exercise all chapters and sorting modes, verify centered camera selection and unobstructed controls, test WebGL-unavailable behavior, and review narrow-screen, keyboard, and accessibility behavior. Accessibility compliance and comprehensive device support have not been established.

## 9. Publication, rights, and educational scope

The user-provided histology image is embedded in the accepted HTML and source template. Before public GitHub publication, confirm that it may be redistributed and whether attribution is required. Do not infer a redistribution license from its appearance in this conversation. Removing or replacing it would change the baseline HTML and should produce a new recorded version.

No repository-wide software/content license is assigned by this preservation record. Select an appropriate license for the material you control and separately review user-supplied images and third-party references. External source links are citations/background, not permission to redistribute their figures, video, logos, or proprietary materials.

The module is an educational simulation, not clinical software, diagnostic guidance, an operating manual, or a validated reconstruction. Preserve its distinction between illustration, measured evidence, assigned labels, and inference.

## 10. References carried forward from the lesson

The following links are preserved from the accepted HTML. This preservation step did not newly verify their bibliographic metadata or re-review their scientific content. The original video is a user-provided learning reference, not an assertion that the entire video was transcribed or reproduced.

- [Vang, Shih and Kurman (2009), Ovarian low-grade and high-grade serous carcinoma.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2745605/)
- [The Many Faces of Serous Neoplasms and Related Lesions of the Female Pelvis: A Review.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8989637/)
- [Xu et al. (2024), Spatiotemporal architecture of immune cells and cancer-associated fibroblasts in high-grade serous ovarian carcinoma.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11023532/)
- [Shih et al. (2018), Identification of grade and origin specific cell populations in serous epithelial ovarian cancer by single cell RNA-seq.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6211742/)
- [BD Influx Cell Sorter User’s Guide.](https://www.bdbiosciences.com/content/dam/bdb/marketing-documents/BD_Influx_User_Guide.pdf)
- [10x Genomics, CG000720 Rev A: Flow Cytometry Guidance for Single Cell Protocols.](https://cdn.10xgenomics.com/image/upload/v1704391366/support-documents/CG000720_TechNote_FlowCytometryGuidance_RevA.pdf)
- [Abcam: Fluorescence-minus-one controls.](https://www.abcam.com/en-us/technical-resources/protocols/fluorescence-minus-one-controls)
- [Targeting the Microenvironment in High Grade Serous Ovarian Cancer.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6115937/)
- [10x Genomics: How does single-cell RNA-seq work?](https://www.10xgenomics.com/blog/how-does-single-cell-rna-seq-work)
- [Cell Ranger glossary](https://www.10xgenomics.com/support/software/cell-ranger/latest/resources/cr-glossary)
- [Gene-expression algorithms and counting](https://www.10xgenomics.com/support/software/cell-ranger/latest/algorithms-overview/cr-gex-algorithm)
- [User-provided video reference](https://www.youtube.com/watch?v=uFrrKHB9weY)

## 11. Instructions for a future editor or AI collaborator

Use the accompanying `index.html` and this record as the baseline. Open the actual files before editing; a filename, remembered summary, or screenshot is not a substitute for the source. Keep the original mucosal example, accepted V10 ovarian architecture, FACS section, five-cell molecular model, and continuous capture-to-cDNA sequence unless a new change is explicitly requested.

When combining modules, preserve relative asset paths or update them deliberately. Do not replace working 3D interactions with still images, merge distinct teaching cohorts without an explicit mapping, imply that marker gates establish tumor identity, or portray invented depth and fluorescence as patient measurements. Label future additions and unresolved validation work explicitly.
