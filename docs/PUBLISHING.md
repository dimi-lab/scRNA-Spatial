# GitHub repository and Pages

The repository destination is [dimi-lab/scRNA-Spatial](https://github.com/dimi-lab/scRNA-Spatial). The root README is the standard GitHub entry page; the optional Pages site serves the executable animations, browser guides, and exercise downloads.

1. Review the home page, exercise guides, source notices, and `docs/VALIDATION.md`. Choose a license for material you control and resolve the supplied images' redistribution/attribution status before public publication, as recorded in `NOTICE.md`.
2. Use `dimi-lab/scRNA-Spatial`. The root README needs no theme or custom GitHub styling.
3. Commit reviewed changes and push them to the `main` branch using your preferred Git client. The remote URL is `https://github.com/dimi-lab/scRNA-Spatial.git`. Exclude `_site/`, `tmp/`, and generated exercise outputs, as the supplied `.gitignore` rules specify. There are no files approaching GitHub's 100 MiB per-file limit; the largest source file is approximately 16 MB.
4. Push the reviewed repository. The validation workflow checks imported-file integrity, packaged manifests, cross-exercise matrix identity, local navigation, JavaScript syntax, and the generated site/bundles.
5. To enable the interactive site, choose **Settings → Pages → Source: GitHub Actions**. Then run **Actions → Deploy course site → Run workflow** on the reviewed branch. The Pages workflow is manual; ordinary pushes run validation without deploying.

After Pages is enabled and deployed, the expected project URL is `https://dimi-lab.github.io/scRNA-Spatial/`. This URL is a deployment target, not a claim that the site is live. All internal links are relative so the site works under that path. The optional Pages site uses a plain document layout and includes exercise download ZIPs, static lessons, guides, and the lecture; raw repository-only records are left out of the web artifact.

The site is generated with the Python standard library. There is no npm/Jekyll build, external CDN, or web analytics in the new landing page. Individual supplied lessons retain their original citation links and embedded code.

