"""Build four self-contained student ZIPs using only the standard library."""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import zipfile
from html.parser import HTMLParser
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXCLUDED = {"__pycache__", ".Rproj.user", "output", "replay", "source_downloads"}
CATALOG = ROOT / "assets/downloads.json"


class ReportParts(HTMLParser):
    def __init__(self, text):
        super().__init__()
        self.active = None
        self.buffer = []
        self.data = {}
        self.scripts = []
        self.styles = []
        self.feed(text)

    def handle_starttag(self, tag, attrs):
        if tag in {"script", "style"}:
            self.active = (tag, dict(attrs))
            self.buffer = []

    def handle_data(self, value):
        if self.active:
            self.buffer.append(value)

    def handle_endtag(self, tag):
        if self.active and tag == self.active[0]:
            _, attrs = self.active
            value = "".join(self.buffer)
            if tag == "style":
                self.styles.append(value)
            elif attrs.get("type") == "application/json":
                self.data[attrs["id"]] = value
            else:
                self.scripts.append(value)
            self.active = None


def json_bytes(value):
    return (json.dumps(value, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


def csv_bytes(header, records):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(records)
    return stream.getvalue().encode("utf-8")


def compressed(payload):
    stream = io.BytesIO()
    with gzip.GzipFile(fileobj=stream, mode="wb", filename="", mtime=0) as out:
        out.write(payload)
    return stream.getvalue()


def spatial_entries():
    folder = ROOT / "exercises/optional-spatial"
    report_name = "GSE211956_SP1_teaching_report.html"
    report = (folder / report_name).read_bytes()
    parts = ReportParts(report.decode("utf-8"))
    data = {key: json.loads(value) for key, value in parts.data.items()}
    sample = data["report-data"]["samples"]["SP1"]
    q = sample["q"]
    n = len(q["barcode"])
    if n != 2940 or any(len(value) != n for value in q.values()):
        raise ValueError("Unexpected SP1 spot metadata shape")
    if len(parts.scripts) != 3:
        raise ValueError("Expected the report's three embedded JavaScript components")
    entries = {
        report_name: report,
        "SP1_report.md": (folder / "SP1_report.md").read_bytes(),
        "README.md": (folder / "BUNDLE_README.md").read_bytes(),
        "START_HERE.html": (
            '<!doctype html><html lang="en"><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width,initial-scale=1">'
            '<title>Exercise 4 optional spatial example</title>'
            '<h1>Exercise 4 optional spatial example</h1>'
            '<p><a href="' + report_name + '">Open the interactive SP1 report</a></p>'
            '<p>No installation is needed. The report works offline.</p>'
            '<p>Browse the same spots on tissue, UMAP and t-SNE; inspect QC, genes and reference heatmaps.</p>'
            '<p>See README.md for the included prepared data, metadata and source files, '
            'and SP1_report.md for study attribution and methods.</p></html>\n'
        ).encode("utf-8"),
        "source/styles.css": "\n".join(parts.styles).encode("utf-8"),
        "metadata/sample-summary.json": json_bytes({
            "summary": sample["summary"], "audit": sample["audit"],
            "reference_coverage": data["celltype-comparison-data"]["reference_coverage"],
            "embedding_audit": data["cluster-embedding-data"]["samples"]["SP1"]["audit"]}),
        "metadata/source.json": json_bytes({
            "source_report": report_name,
            "source_report_sha256": hashlib.sha256(report).hexdigest(),
            "dataset": "GSE211956", "sample": "GSM6506110 / SP1 / P1",
            "scope": "Prepared values and metadata embedded in the supplied browsing report. "
                     "The selected-gene exports contain the report's 38-gene display panel, "
                     "not a full-transcriptome input matrix. Values retain report precision. "
                     "The parent R analysis workflow was not supplied.",
            "original_analysis_rerun": False})
    }
    for key, value in parts.data.items():
        entries[f"data/{key}.json"] = value.encode("utf-8")
    for name, value in zip(("tissue-explorer.js", "reference-heatmaps.js", "linked-embeddings.js"), parts.scripts):
        entries[f"source/{name}"] = value.encode("utf-8")
    entries["metadata/spot-metadata.csv"] = csv_bytes(list(q), zip(*(q[key] for key in q)))
    for key, name in (("raw", "selected-gene-counts.csv.gz"), ("norm", "selected-gene-normalized.csv.gz")):
        if len(sample[key]) != 38 or any(len(values) != n for values in sample[key].values()):
            raise ValueError("Unexpected SP1 selected-gene matrix shape")
        entries[f"data/{name}"] = compressed(csv_bytes(
            ["gene", *q["barcode"]], ([gene, *values] for gene, values in sample[key].items())))
    embedding = data["cluster-embedding-data"]["samples"]["SP1"]
    coords = embedding["coords"]
    entries["data/embedding-coordinates.csv"] = csv_bytes(
        ["barcode", *coords],
        ([q["barcode"][index], *(values[j] for values in coords.values())]
         for j, index in enumerate(embedding["indices"])))
    entries["MANIFEST_SHA256.csv"] = csv_bytes(
        ["file", "bytes", "sha256"],
        ([name, len(payload), hashlib.sha256(payload).hexdigest()] for name, payload in sorted(entries.items())))
    return entries


def build_downloads(out_dir):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
    overrides = json.loads((ROOT / "provenance/repository-overrides.json").read_text(encoding="utf-8"))["overrides"]
    originals = {x["path"]: ROOT / x["original_copy"] for x in overrides if x.get("restore_in_download", True)}
    downloads = []
    for exercise in catalog["exercises"]:
        if exercise["kind"] == "spatial":
            entries = spatial_entries()
        else:
            folder = ROOT / exercise["folder"]
            entries = {}
            for path in sorted(folder.rglob("*")):
                rel = path.relative_to(folder)
                if not path.is_file() or EXCLUDED.intersection(rel.parts):
                    continue
                if path.suffix in {".zip", ".pyc"} or path.name in {".Rhistory", ".RData", "Rplots.pdf"}:
                    continue
                entries[rel.as_posix()] = originals.get(path.relative_to(ROOT).as_posix(), path).read_bytes()
        target = out_dir / exercise["filename"]
        with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as out:
            for name, payload in sorted(entries.items()):
                info = zipfile.ZipInfo(f"{exercise['archive_root']}/{name}", (2026, 12, 7, 0, 0, 0))
                info.compress_type = zipfile.ZIP_DEFLATED
                info.external_attr = 0o100644 << 16
                out.writestr(info, payload, compresslevel=6)
        record = dict(exercise, bytes=target.stat().st_size,
                      sha256=hashlib.sha256(target.read_bytes()).hexdigest(), files=len(entries),
                      url=f"https://github.com/{catalog['repository']}/releases/download/{catalog['release_tag']}/{target.name}")
        downloads.append(record)
        print(f"Exercise {exercise['id']}: {len(entries)} files, {record['bytes']/1_000_000:.1f} MB")
    (out_dir / "downloads.json").write_bytes(json_bytes(dict(catalog, exercises=downloads)))
    return downloads


if __name__ == "__main__":
    build_downloads(ROOT / "_site/downloads")
