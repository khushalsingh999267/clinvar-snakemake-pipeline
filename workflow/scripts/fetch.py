"""Download a URL (or copy a local file) and optionally verify its MD5 checksum.

Usage: python fetch.py SOURCE OUTPUT [--md5 HEX]
"""

from __future__ import annotations

import argparse
import hashlib
import shutil
import sys
import time
import urllib.request
from pathlib import Path


def md5sum(path: Path, chunk: int = 1 << 20) -> str:
    """Return the hex MD5 digest of a file."""
    h = hashlib.md5()
    with path.open("rb") as fh:
        while block := fh.read(chunk):
            h.update(block)
    return h.hexdigest()


def fetch(source: str, out: Path, retries: int = 3) -> None:
    """Download ``source`` to ``out`` atomically, or copy it if it is a local path."""
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(out.suffix + ".part")
    if "://" not in source:
        shutil.copyfile(source, tmp)
    else:
        for attempt in range(1, retries + 1):
            try:
                req = urllib.request.Request(source, headers={"User-Agent": "cvpipe-fetch/0.1"})
                with urllib.request.urlopen(req, timeout=120) as resp, tmp.open("wb") as fh:
                    shutil.copyfileobj(resp, fh, length=1 << 20)
                break
            except OSError as exc:
                print(f"attempt {attempt} failed: {exc}", file=sys.stderr)
                if attempt == retries:
                    raise
                time.sleep(10 * attempt)
    tmp.replace(out)


def main() -> None:
    """Parse arguments, fetch and verify."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source")
    p.add_argument("output", type=Path)
    p.add_argument("--md5", default=None)
    a = p.parse_args()
    fetch(a.source, a.output)
    digest = md5sum(a.output)
    print(f"{digest}  {a.output.name}  <- {a.source}")
    if a.md5 and a.md5.lower() not in ("null", "none", "") and digest != a.md5.lower():
        a.output.unlink()
        sys.exit(f"MD5 mismatch for {a.source}: expected {a.md5}, got {digest}")


if __name__ == "__main__":
    main()
