"""Build the offline/Pages site and standalone exercise downloads (stdlib only)."""
from __future__ import annotations

import shutil
from build_downloads import build_downloads
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "_site"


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
    build_downloads(SITE / "downloads")
    print(f"Site ready: {SITE}")


if __name__ == "__main__":
    build()
