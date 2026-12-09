# Repository preparation checks

Prepared on December 7, 2026, for the user-supplied `dimi-lab/scRNA-Spatial` repository. The checks below distinguish repository integration from execution of the underlying R analyses.

## Scope

The repository checker verifies source-import SHA-256 hashes, archived originals and documented overrides, the three package manifests, exercise entry points, primary-QC cell IDs, downstream metadata order, six unchanged normalized matrices, the fixed 500 + 500 subset, Study B cell uniqueness/counts, local HTML/Markdown links, fragment targets, image alt text, embedded JavaScript syntax, and GitHub per-file size limits. With `--site`, it also validates the built site and every downloadable exercise file against its original or documented course-neutral revision.

The site builder uses the Python standard library and restores original Git configurations inside the downloadable ZIPs. The course-neutral documents and updated package manifests are included in those downloads. Download filenames and outer extraction folders agree with the student guides and supplied package READMEs.

## Reproduce integration checks

```bash
python scripts/check_repository.py
python scripts/build_site.py
python scripts/check_repository.py --site _site
```

## Analysis validation boundary

R is not installed in the preparation environment, so the R analyses and their tests were not rerun here. The bundled package validation files describe earlier supplied runs and remain unchanged. Follow `docs/INSTRUCTOR_GUIDE.md` to execute the full workflows and focused function checks in R before class.

The scaling package's original Python tests can be run from `modules/scaling/` after installing its pinned requirements. Its supplied snapshot is retained as provided; this integration does not newly verify its external literature or refresh its evidence cutoff.

## Browser review

The home page and exercise guides use a plain single-column document layout with white background, normal headings, links, and figures. Navigation labels, image alt text, keyboard focus, and a skip link are retained. The original 3D modules retain their own behavior and accessibility limitations. This is not cross-browser or accessibility certification.

## Completed checks

- The source and built-site integration checks passed, including SHA-256 verification of all 341 imported entries with documented overrides, 304 package-manifest records, and all 307 exercise files inside the three download bundles. Eleven overrides cover three Git configurations, five course-neutral documents, and three updated manifests; every original is archived.
- The scaling package's 10 existing Python unit tests passed using `python -m unittest discover -s tests -v` from `modules/scaling/`.
- The exercise handoffs passed: 9,885 unique starting cells, 9,506 primary-QC cell IDs, matching downstream cell order, six byte-identical normalized matrices between Exercises 2 and 3, a fixed 500 + 500 subset, and 51,786 unique Study B cells.
- Git attribute inspection confirmed that newline conversion is disabled for representative CRLF source CSVs and checksum manifests.
- The initial home page was visually reviewed at narrow and wide browser widths. It has since been simplified to a single-column document layout at the user's request; the current browser checks are recorded in the revision note below.
- Browser navigation through all three exercise guides worked, including the Exercise 1 QC disclosure and Exercise 2 replay instructions.
- Searching the scaling lesson for `Tahoe` returned `1 of 66 observations shown`.
- The procedure lesson rendered the ovarian tissue scene. The FACS selection changed from 5 eligible epithelial examples to 30 eligible live singlets. Chapters 4–10 routed to their expected molecular-stage titles through the count matrix. No warning/error console entries were returned during this smoke check.
- The Klein bottle rendered. Auto-wander advanced the displayed distance; switching to overview and hiding controls retained the persistent 3D guide. No warning/error console entries were returned during this smoke check.
- The three downloads contain 105, 83, and 119 files, respectively. Their compressed sizes are approximately 36.8 MB, 63.0 MB, and 57.8 MB.

These checks establish preservation and integration behavior. They do not newly validate biological labels, certify all animation controls, or replace the R checks before teaching.

## Plain-layout revision

The home page, root README, and exercise guides use general single-cell/spatial transcriptomics course and training language. The home page no longer uses colored panels, a hero layout, decorative graphics, badges, or large display typography. Six scientific figure previews remain. The exercise READMEs, Exercise 3 notice, and optional report template also use neutral naming; originals are archived.

After this revision, all 1,633 repository/site integration checks passed. An additional inspection verified all 304 checksum/byte-count entries against the actual files inside the three exercise ZIPs; no course identifier remained in their Markdown, text, or HTML documents. Analysis code, data, and saved result figures were unchanged.

The rebuilt home page and Exercise 2 guide were reviewed in the browser. The home page reported a white background, six scientific figures, no original course branding, and no horizontal overflow. During that local review, the user-supplied GitHub repository was empty. Publication was requested separately afterward.

## Animation screenshot previews

Two screenshots were captured from the running Chromium lessons: the scRNA-seq whole-droplet scene and a rotated Klein bottle overview. Both appear before the materials list in the README and browser home page. Full captures, scene states, source hashes, crop rectangles, and preview hashes are recorded under `assets/figures/`. The source animations were not modified.

## Optional SP1 spatial example

The supplied standalone HTML report and companion Markdown note were added byte-for-byte under `exercises/optional-spatial/`; the import manifest now records 343 supplied entries. The tissue preview is decoded directly from the report's embedded JPEG. The added guide, home-page section, and Exercise 3 navigation place this optional browsing exercise after Exercise 3.

The rebuilt site passed all 1,860 integration checks, including source hashes, report JavaScript syntax, internal anchors, companion-note links, and preservation of both originals in the site output. The optional report returned HTTP 200. Section-order checks confirmed that the optional section follows Exercise 3 in the README and browser home page.

Browser smoke checks confirmed that the guide opens the report, the t-SNE control switches to perplexity 50, cluster C02 and COL1A1 can be selected, and the paired heatmaps switch to normalized abundance. No warning/error console entries were returned. Source images, QC decisions, values, clusters, and embeddings were not recomputed or edited. These checks verify integration and interaction, not new scientific validation.

## Updated lecture presentation

The later-supplied main-and-supplementary PDF replaces the canonical lecture file without changing its path. The copy matches the supplied file byte-for-byte and opens as 51 pages. Representative pages were rendered and inspected; the Exercise 1, 2, and 3 headings remain at pages 9, 20, and 24, preserving guide links. The current import hash and superseded Git revision are recorded in provenance. The supplied PDF content was not edited.

## Four direct student downloads

The home page and README now identify the repository as course companion materials for teaching single-cell and spatial transcriptomics analytics. Both include a four-exercise ZIP table and repeat the direct download link in each exercise section. Student instructions start with downloading and extracting one bundle. `assets/downloads.json` records the versioned release URLs; the generated download manifest records byte sizes and SHA-256 digests.

The four archives contain 105, 83, 119, and 18 files and are approximately 36.8, 63.0, 57.8, and 10.0 MB. The first three preserve the previously validated teaching packages. Exercise 4 includes the original SP1 report/note, a portable browser start page, its three original JSON data blocks, 38-gene count/normalized display exports, 2,940-spot metadata, 2,884-spot coordinates, and the embedded JavaScript/CSS source. These exports preserve report values and precision; they do not add an unavailable full source matrix or parent R workflow.

All 1,985 repository/site checks passed, including 111 checks on the fourth bundle's originals, checksums, JSON identity, CSV values, spot IDs, and embedding coordinates. The fourth ZIP was extracted and its start-page links resolved within its own folder. The local home page was reviewed in a browser: all four ZIP links and the subtitle were visible, with no horizontal overflow. No analysis was rerun.
