"""Validate course integration and original payloads without analysis dependencies.

This checks provenance, navigation, packaging, and handoffs. It does not execute R
or claim that saved reference results constitute a new analysis run.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import shutil
import subprocess
import zipfile
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
FAILURES: list[str] = []
COUNTS: Counter = Counter()


def check(condition: bool, message: str, category: str) -> None:
    COUNTS[category] += 1
    if not condition:
        FAILURES.append(message)


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path: Path, delimiter: str = ",") -> list[dict]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


class HTML(HTMLParser):
    def __init__(self, body: str):
        super().__init__()
        self.references: list[str] = []
        self.ids: set[str] = set()
        self.images: list[dict] = []
        self.feed(body)

    def handle_starttag(self, tag: str, attrs: list) -> None:
        values = dict(attrs)
        if "id" in values:
            self.ids.add(values["id"])
        for attr in ("src", "href"):
            if values.get(attr):
                self.references.append(values[attr])
        if tag == "img":
            self.images.append(values)


def links(path: Path, base: Path, allow_downloads: bool = False) -> None:
    parser = HTML(path.read_text(encoding="utf-8"))
    for reference in parser.references:
        url = urlsplit(reference)
        if url.scheme or url.netloc:
            continue
        target = (path.parent / unquote(url.path)).resolve() if url.path else path
        if target.is_dir():
            target = target / "index.html"
        if allow_downloads and target.parent == ROOT / "downloads":
            continue  # Downloads are generated in _site, never tracked at root.
        check(target.is_relative_to(base) and target.is_file(),
              f"Broken or escaping link: {path.relative_to(base)} -> {reference}", "local_links")
        if url.fragment and target.is_file() and target.suffix == ".html":
            ids = parser.ids if target == path else HTML(target.read_text(encoding="utf-8")).ids
            check(unquote(url.fragment) in ids,
                  f"Missing fragment: {path.relative_to(base)} -> {reference}", "fragments")
    if path == base / "index.html" or path.parent == base / "guides" or path == base / "exercises/optional-spatial/index.html":
        for image in parser.images:
            check(bool(image.get("alt")), f"Image without alt text: {path}", "accessibility")


def syntax(path: Path) -> None:
    node = shutil.which("node")
    if not node:
        FAILURES.append("Node.js is required for the embedded JavaScript syntax check.")
        return
    source = path.read_text(encoding="utf-8")
    # Extract executable inline scripts; exclude JSON/data script tags.
    scripts = re.findall(r"<script\b([^>]*)>([\s\S]*?)</script\s*>", source, re.I)
    for n, (attrs, body) in enumerate(scripts):
        if re.search(r'\btype=[\"\'](?:application/(?:ld\+)?json|text/plain)', attrs, re.I):
            continue
        result = subprocess.run([node, "--check"], input=body,
                                capture_output=True, text=True, encoding="utf-8")
        check(result.returncode == 0,
              f"JavaScript syntax: {path.relative_to(ROOT)} script {n}: {result.stderr}", "javascript")


def validate(site: Path | None) -> None:
    imported = json.loads((ROOT / "provenance/import-manifest.json").read_text(encoding="utf-8"))["files"]
    modifications = json.loads((ROOT / "provenance/repository-overrides.json").read_text(encoding="utf-8"))["overrides"]
    overrides = {entry["path"]: entry for entry in modifications}
    for entry in imported:
        path = ROOT / entry["path"]
        expected = overrides.get(entry["path"], {}).get("repository_sha256", entry["sha256"])
        check(path.is_file() and digest(path) == expected,
              f"Imported file changed: {entry['path']}", "import_hashes")
    for entry in modifications:
        original = ROOT / entry["original_copy"]
        check(original.is_file() and digest(original) == entry["original_sha256"],
              f"Archived source missing: {entry['path']}", "override_provenance")
    for n in (1, 2, 3):
        folder = ROOT / "exercises" / f"exercise-{n}"
        for entry in rows(folder / "MANIFEST_SHA256.csv"):
            path = folder / entry["file"]
            key = path.relative_to(ROOT).as_posix()
            expected = overrides.get(key, {}).get("repository_sha256", entry["sha256"])
            check(path.is_file() and digest(path) == expected,
                  f"Package manifest mismatch: {key}", "package_hashes")
        for name in ("START_HERE.R", "run_all.R", "README.md", "NOTICE.md", "DATA_DICTIONARY.md"):
            check((folder / name).is_file(), f"Missing entry file: {folder / name}", "exercise_entrypoints")
    ex1 = ROOT / "exercises/exercise-1"
    ex2 = ROOT / "exercises/exercise-2"
    ex3 = ROOT / "exercises/exercise-3"
    qc = rows(ex1 / "expected_results/qc/tables/cell_decisions.csv")
    a2 = rows(ex2 / "data/metadata/cell_metadata.csv.gz")
    a3 = rows(ex3 / "data/A/cell_metadata.csv.gz")
    selected = (ex1 / "expected_results/qc/tables/keep_primary_cell_ids.txt").read_text().splitlines()
    check(len(qc) == 9885 and len({x['cell_id'] for x in qc}) == 9885,
          "Exercise 1 deposited-cell IDs/counts differ", "handoffs")
    check(len(selected) == 9506 and set(selected) == {x['cell_id'] for x in a2},
          "Exercise 1 primary QC -> Exercise 2 IDs differ", "handoffs")
    check(len(a2) == len(a3) == 9506 and
          [x['cell_id'] for x in a2] == [x['cell_id'] for x in a3],
          "Exercise 2 -> 3 cell counts/order differ", "handoffs")
    matrices = sorted((ex2 / "data/normalized").glob("*.rds"))
    check(len(matrices) == 6, "Expected six Study A matrices", "handoffs")
    for path in matrices:
        other = ex3 / "data/A/normalized" / path.name
        check(other.is_file() and digest(path) == digest(other),
              f"Exercise 2 -> 3 matrix mismatch: {path.name}", "handoffs")
    subset = rows(ex1 / "input/cell_metadata_1000.csv")
    check(len(subset) == 1000 and sorted(Counter(x['comparison_group'] for x in subset).values()) == [500, 500],
          "Exercise 1 fixed 500 + 500 subset differs", "handoffs")
    study_b = rows(ex3 / "data/B/GSE165897_cellInfo_HGSOC.tsv.gz", "\t")
    check(len(study_b) == len({x['cell'] for x in study_b}) == 51786,
          "Study B deposited cell count/uniqueness differs", "handoffs")
    authored = [ROOT / "index.html", *sorted((ROOT / "guides").glob("*.html")),
                ROOT / "exercises/optional-spatial/index.html"]
    lessons = [ROOT / f"modules/{name}/index.html" for name in ("scaling", "scrna-animation", "klein-bottle")]
    lessons.append(ROOT / "exercises/optional-spatial/GSE211956_SP1_teaching_report.html")
    for path in authored + lessons:
        links(path, ROOT, allow_downloads=True)
    for path in lessons:
        syntax(path)
    markdown = [ROOT / "README.md", ROOT / "NOTICE.md", *sorted((ROOT / "docs").glob("*.md")),
                ROOT / "assets/figures/README.md", ROOT / "modules/scrna-animation/README.md",
                ROOT / "exercises/optional-spatial/README.md", ROOT / "exercises/optional-spatial/SP1_report.md"]
    for path in markdown:
        for reference in re.findall(r"\]\(([^)]+)\)", path.read_text(encoding="utf-8")):
            url = urlsplit(reference)
            if url.scheme or url.netloc or not url.path:
                continue
            target = (path.parent / unquote(url.path)).resolve()
            check(target.is_relative_to(ROOT) and target.exists(),
                  f"Broken Markdown link: {path.relative_to(ROOT)} -> {reference}", "markdown_links")
    catalog = json.loads((ROOT / "assets/downloads.json").read_text(encoding="utf-8"))
    check([x["id"] for x in catalog["exercises"]] == [1, 2, 3, 4],
          "The student download catalog must contain exactly four exercises", "download_navigation")
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    home = (ROOT / "index.html").read_text(encoding="utf-8")
    check(catalog["description"] in readme and catalog["description"] in home,
          "Missing course companion subtitle", "download_navigation")
    for exercise in catalog["exercises"]:
        url = f"https://github.com/{catalog['repository']}/releases/download/{catalog['release_tag']}/{exercise['filename']}"
        check(readme.count(url) >= 2 and home.count(url) >= 2,
              f"Exercise {exercise['id']} needs download links at the top and in its section", "download_navigation")
    for path in ROOT.rglob("*"):
        if not path.is_file() or {".git", "_site", "tmp", "__pycache__", ".venv"}.intersection(path.relative_to(ROOT).parts):
            continue
        check(path.stat().st_size < 100 * 1024 * 1024,
              f"File exceeds GitHub's 100 MiB limit: {path.relative_to(ROOT)}", "file_sizes")
    if site:
        check((site / ".nojekyll").is_file(), "Missing .nojekyll", "site")
        for path in [site / "index.html", *sorted((site / "guides").glob("*.html")),
                     *[site / f"modules/{name}/index.html" for name in ("scaling", "scrna-animation", "klein-bottle")],
                     site / "exercises/optional-spatial/index.html",
                     site / "exercises/optional-spatial/GSE211956_SP1_teaching_report.html"]:
            check(path.is_file(), f"Missing built page: {path}", "site")
            if path.is_file():
                links(path, site)
        for entry in imported:
            if entry["path"].startswith("exercises/optional-spatial/"):
                path = site / entry["path"]
                check(path.is_file() and digest(path) == entry["sha256"],
                      f"Built optional spatial source differs: {entry['path']}", "site_hashes")
        for n in (1, 2, 3):
            archive = site / f"downloads/exercise-{n}.zip"
            check(archive.is_file(), f"Missing download: {archive}", "bundles")
            if not archive.is_file():
                continue
            expected = [x for x in imported if x["path"].startswith(f"exercises/exercise-{n}/")]
            with zipfile.ZipFile(archive) as bundle:
                check(bundle.testzip() is None, f"Corrupt ZIP: {archive}", "bundles")
                check(len(bundle.namelist()) == len(expected), f"Unexpected archive entries: {archive}", "bundles")
                for entry in expected:
                    name = f"Exercise_{n}_course/" + entry["path"].split(f"exercise-{n}/", 1)[1]
                    found = name in bundle.namelist()
                    modification = overrides.get(entry["path"], {})
                    expected_hash = entry["sha256"] if modification.get("restore_in_download", True) else modification["repository_sha256"]
                    check(found and hashlib.sha256(bundle.read(name)).hexdigest() == expected_hash,
                          f"Download differs from the documented package: {name}", "bundle_hashes")
        generated = json.loads((site / "downloads/downloads.json").read_text(encoding="utf-8"))
        check(len(generated["exercises"]) == 4, "Missing generated download records", "bundles")
        for exercise in generated["exercises"]:
            path = site / "downloads" / exercise["filename"]
            check(path.is_file() and path.stat().st_size == exercise["bytes"] and digest(path) == exercise["sha256"],
                  f"Download record mismatch: {exercise['filename']}", "bundles")
        archive = site / "downloads/exercise-4-spatial.zip"
        with zipfile.ZipFile(archive) as bundle:
            prefix = "Exercise_4_spatial/"
            check(bundle.testzip() is None, "Corrupt Exercise 4 ZIP", "spatial_bundle")
            for entry in imported:
                if entry["path"].startswith("exercises/optional-spatial/"):
                    name = prefix + Path(entry["path"]).name
                    check(hashlib.sha256(bundle.read(name)).hexdigest() == entry["sha256"],
                          f"Exercise 4 original changed: {name}", "spatial_bundle")
            manifest = csv.DictReader(io.StringIO(bundle.read(prefix + "MANIFEST_SHA256.csv").decode("utf-8")))
            for entry in manifest:
                payload = bundle.read(prefix + entry["file"])
                check(len(payload) == int(entry["bytes"]) and hashlib.sha256(payload).hexdigest() == entry["sha256"],
                      f"Exercise 4 manifest mismatch: {entry['file']}", "spatial_bundle")
            from build_downloads import ReportParts
            source = ReportParts((ROOT / "exercises/optional-spatial/GSE211956_SP1_teaching_report.html").read_text(encoding="utf-8"))
            for key, value in source.data.items():
                check(json.loads(bundle.read(prefix + f"data/{key}.json")) == json.loads(value),
                      f"Exercise 4 JSON changed: {key}", "spatial_bundle")
            sample = json.loads(source.data["report-data"])["samples"]["SP1"]
            q = sample["q"]
            metadata = list(csv.DictReader(io.StringIO(bundle.read(prefix + "metadata/spot-metadata.csv").decode("utf-8"))))
            check(len(metadata) == 2940 and [x["barcode"] for x in metadata] == q["barcode"],
                  "Exercise 4 spot IDs/count differ", "spatial_bundle")
            for kind, filename in (("raw", "selected-gene-counts.csv.gz"), ("norm", "selected-gene-normalized.csv.gz")):
                matrix = list(csv.reader(io.StringIO(gzip.decompress(bundle.read(prefix + "data/" + filename)).decode("utf-8"))))
                check(matrix[0][1:] == q["barcode"] and len(matrix) == 39,
                      f"Exercise 4 matrix dimensions differ: {kind}", "spatial_bundle")
                for row in matrix[1:]:
                    expected = sample[kind][row[0]]
                    same = len(row[1:]) == len(expected) and all(
                        (actual == "" if original is None else float(actual) == original)
                        for actual, original in zip(row[1:], expected))
                    check(same, f"Exercise 4 values changed: {kind}/{row[0]}", "spatial_bundle")
            embedding = json.loads(source.data["cluster-embedding-data"])["samples"]["SP1"]
            coords = list(csv.DictReader(io.StringIO(bundle.read(prefix + "data/embedding-coordinates.csv").decode("utf-8"))))
            check(len(coords) == 2884 and [x["barcode"] for x in coords] == [q["barcode"][i] for i in embedding["indices"]],
                  "Exercise 4 embedding IDs/count differ", "spatial_bundle")
            for key, values in embedding["coords"].items():
                check(all(float(row[key]) == value for row, value in zip(coords, values)),
                      f"Exercise 4 coordinates changed: {key}", "spatial_bundle")
    for category, count in sorted(COUNTS.items()):
        print(f"{category}: {count} checks")
    if FAILURES:
        for message in FAILURES:
            print(f"FAIL: {message}")
        raise SystemExit(f"{len(FAILURES)} failures")
    print(f"PASS: {sum(COUNTS.values())} integration checks. R analyses were not executed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, help="Also validate a generated site and exercise downloads")
    args = parser.parse_args()
    validate(args.site.resolve() if args.site else None)
