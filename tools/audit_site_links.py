#!/usr/bin/env python3
"""Audit local asset links in the generated site HTML pages.

Checks that every relative ``href``/``src`` target and same-page ``#anchor``
reference in ``docs/*.html`` resolves, and that local ``id`` values are unique.
Exit status is non-zero when any link is broken.
"""
import argparse
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DOCS = ROOT / "docs"
ATTR = re.compile(r'(?:href|src)="([^"]+)"')
ID = re.compile(r'\bid="([^"]+)"')
SKIP = ("http://", "https://", "mailto:", "data:", "javascript:")


def audit_page(page, docs_root):
    text = page.read_text(encoding="utf-8")
    errors = []
    ids = ID.findall(text)
    seen = set()
    for value in ids:
        if value in seen:
            errors.append(f"duplicate id #{value}")
        seen.add(value)
    for url in ATTR.findall(text):
        if url.startswith(SKIP) or url == "#":
            continue
        if url.startswith("#"):
            if url[1:] not in seen:
                errors.append(f"missing anchor {url}")
            continue
        target, _, fragment = url.partition("#")
        path = (page.parent / target.split("?")[0]).resolve()
        if not path.exists():
            path = (Path(docs_root).resolve() / target.split("?")[0]).resolve()
        if not path.exists():
            errors.append(f"missing asset {url}")
        elif fragment and path.suffix == ".html":
            other = ID.findall(path.read_text(encoding="utf-8"))
            if fragment not in other:
                errors.append(f"missing anchor {url}")
    return errors


def audit(docs_root):
    docs_root = Path(docs_root)
    failures = []
    for page in sorted(docs_root.glob("*.html")):
        for error in audit_page(page, docs_root):
            failures.append(f"{page.name}: {error}")
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("docs_root", nargs="?", default=str(DEFAULT_DOCS))
    args = parser.parse_args()
    failures = audit(args.docs_root)
    for line in failures:
        print(line)
    if failures:
        raise SystemExit(f"{len(failures)} broken site link(s)")
    print("site links ok")


if __name__ == "__main__":
    main()
