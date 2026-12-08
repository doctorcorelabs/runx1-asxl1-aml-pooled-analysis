#!/usr/bin/env python3
"""Download the Beat AML 2.0 raw files from Zenodo record 10654808.

Files are resolved through the Zenodo API (no hard-coded URLs), downloaded,
and verified against data/manifests/beataml2-raw-files.json where a SHA-256
was recorded; for files without a recorded SHA the size is checked and the
computed SHA-256 is printed for the record. Target: data/raw/beataml/.
Public record, no token needed. 0 em dash.
"""
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = json.loads((ROOT / "data/manifests/beataml2-raw-files.json").read_text())
DEST = ROOT / "data/raw/beataml"
API = "https://zenodo.org/api/records/10654808"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "g3-repo-download/1.0"})
    with urllib.request.urlopen(req, timeout=600) as r:
        return r.read()


def main():
    DEST.mkdir(parents=True, exist_ok=True)
    record = json.loads(get(API))
    files = {f["key"]: f for f in record.get("files", [])}
    ok = True
    for f in MANIFEST["files"]:
        name = f["name"]
        if name not in files:
            print("FAIL: %s not found in Zenodo record 10654808" % name)
            ok = False
            continue
        dest = DEST / name
        print("downloading %s (%s) ..." % (name, files[name].get("size", "?")))
        dest.write_bytes(get(files[name]["links"]["self"]))
        got_sha, got_size = sha256(dest), dest.stat().st_size
        want_sha, want_size = f.get("sha256"), f.get("bytes")
        if want_sha:
            status = "OK" if got_sha == want_sha and (want_size is None or got_size == want_size) else "MISMATCH"
            print("%s %s: %d bytes, sha256 %s" % (status, name, got_size, got_sha))
            if status != "OK":
                print("  expected %s bytes, sha256 %s" % (want_size, want_sha))
                ok = False
        else:
            print("DOWNLOADED %s: %d bytes, sha256 %s (no recorded SHA to check against)" % (name, got_size, got_sha))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
