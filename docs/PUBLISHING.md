# GitHub repository and Pages

The repository destination is [dimi-lab/scRNA-Spatial](https://github.com/dimi-lab/scRNA-Spatial). The root README is the standard GitHub entry page; the optional Pages site serves the executable animations, browser guides, and exercise downloads.

1. Review the home page, exercise guides, source notices, and `docs/VALIDATION.md`. Choose a license for material you control and resolve the supplied images' redistribution/attribution status before public publication, as recorded in `NOTICE.md`.
2. Use `dimi-lab/scRNA-Spatial`. The root README needs no theme or custom GitHub styling.
3. Commit reviewed changes and push them to the `main` branch using your preferred Git client. The remote URL is `https://github.com/dimi-lab/scRNA-Spatial.git`. Exclude `_site/`, `tmp/`, and generated exercise outputs, as the supplied `.gitignore` rules specify. There are no files approaching GitHub's 100 MiB per-file limit; all individual source files remain below that limit.
4. Push the reviewed repository. The validation workflow checks imported-file integrity, packaged manifests, cross-exercise matrix identity, local navigation, JavaScript syntax, and the generated site/bundles.
5. To enable the interactive site, choose **Settings → Pages → Source: GitHub Actions**. Then run **Actions → Deploy course site → Run workflow** on the reviewed branch. The Pages workflow is manual; ordinary pushes run validation without deploying.

After Pages is enabled and deployed, the expected project URL is `https://dimi-lab.github.io/scRNA-Spatial/`. This URL is a deployment target, not a claim that the site is live. All internal links are relative so the site works under that path. The optional Pages site uses a plain document layout and includes exercise download ZIPs, static lessons, guides, and the lecture; raw repository-only records are left out of the web artifact.

The site is generated with the Python standard library. There is no npm/Jekyll build, external CDN, or web analytics in the new landing page. Individual supplied lessons retain their original citation links and embedded code.


## Exercise ZIP releases

`assets/downloads.json` defines the four student packages and the versioned GitHub release used by public download links. `scripts/build_downloads.py` builds all four bundles; `scripts/build_site.py` also calls it. ZIPs are generated under `_site/downloads/` and are distributed as release assets rather than committed to Git.

```bash
python scripts/build_site.py
python scripts/check_repository.py --site _site
```

Upload `exercise-1.zip`, `exercise-2.zip`, `exercise-3.zip`, and `exercise-4-spatial.zip` to the release tag in the catalog. Verify sizes and SHA-256 digests against the generated `downloads.json`, then publish the release. The prominent home-page and guide links point directly to those assets. Students need only save, extract, and open the included start file. When issuing a new version, use a new release tag and update the catalog and public links together.

The fourth bundle preserves the original standalone report and note, exports its embedded JSON plus selected-gene/spot/coordinate CSVs, and exposes its JavaScript/CSS source. It does not add a full original count matrix or a parent R workflow that was not supplied.

For a local browser preview during maintenance:

```bash
python -m http.server 8000 --bind 127.0.0.1 --directory _site
```

Open http://127.0.0.1:8000. These commands are maintainer instructions; they are not required for student ZIP downloads.
