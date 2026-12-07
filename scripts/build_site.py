"""Build the offline/Pages site and standalone exercise downloads (stdlib only)."""
from __future__ import annotations

import shutil
import zipfile
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "_site"
EXCLUDED = {"__pycache__", ".Rproj.user", "output", "replay", "source_downloads"}


def build() -> None:
    # Copy known paths only. Never recursively remove a user-selected destination.
    SITE.mkdir(exist_ok=True)
    for name in ("index.html", "assets", "guides", "modules", "lectures"):
        source, target = ROOT / name, SITE / name
        if source.is_dir():
            shutil.copytree(source, target, dirs_exist_ok=True,
                            ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        else:
            shutil.copy2(source, target)
    (SITE / ".nojekyll").write_text("", encoding="utf-8")
    optional = Path("exercises/optional-spatial")
    shutil.copytree(ROOT / optional, SITE / optional, dirs_exist_ok=True)
    downloads = SITE / "downloads"
    downloads.mkdir(exist_ok=True)
    overrides = json.loads((ROOT / "provenance/repository-overrides.json").read_text(encoding="utf-8"))
    original_files = {x["path"]: ROOT / x["original_copy"] for x in overrides["overrides"]
                      if x.get("restore_in_download", True)}
    for n in (1, 2, 3):
        folder = ROOT / "exercises" / f"exercise-{n}"
        target = downloads / f"exercise-{n}.zip"
        # Match original extraction names, which are referenced in package READMEs.
        archive_root = f"Exercise_{n}_course"
        count = 0
        with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as out:
            for path in sorted(folder.rglob("*")):
                rel = path.relative_to(folder)
                if not path.is_file() or EXCLUDED.intersection(rel.parts):
                    continue
                if path.suffix in {".zip", ".pyc"} or path.name in {".Rhistory", ".RData", "Rplots.pdf"}:
                    continue
                # Fixed timestamps and sorted paths produce repeatable archives.
                item = zipfile.ZipInfo(f"{archive_root}/{rel.as_posix()}", (2026, 12, 7, 0, 0, 0))
                item.compress_type = zipfile.ZIP_DEFLATED
                item.external_attr = 0o100644 << 16
                payload = original_files.get(path.relative_to(ROOT).as_posix(), path)
                out.writestr(item, payload.read_bytes(), compresslevel=6)
                count += 1
        print(f"Exercise {n}: {count} files, {target.stat().st_size / 1_000_000:.1f} MB")
    print(f"Site ready: {SITE}")


if __name__ == "__main__":
    build()
