#!/usr/bin/env python3
"""Download the AMLSG raw files from the public GitHub repo gerstung-lab/AML-multistage.

The exact paths are resolved through the GitHub API (no hard-coded tree layout),
then each file is downloaded from raw.githubusercontent.com and verified against
data/manifests/amlsg-raw-files.json (SHA-256 + size). Target: data/raw/amls-g/.
Public repo, no token needed. 0 em dash.
"""
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = json.loads((ROOT / "data/manifests/amlsg-raw-files.json").read_text())
DEST = ROOT / "data/raw/amls-g"
API = "https://api.github.com/repos/gerstung-lab/AML-multistage/git/trees/HEAD?recursive=1"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "g3-repo-download/1.0",
                                               "Accept": "application/vnd.github+json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read()


def main():
    DEST.mkdir(parents=True, exist_ok=True)
    tree = json.loads(get(API))
    paths = {t["path"]: t for t in tree.get("tree", []) if t.get("type") == "blob"}
    ok = True
    for f in MANIFEST["files"]:
        name, want_sha, want_size = f["name"], f["sha256"], f["bytes"]
        hits = [p for p in paths if p.endswith("/" + name) or p == name]
        if not hits:
            print("FAIL: %s not found in the AML-multistage tree" % name)
            ok = False
            continue
        raw = "https://raw.githubusercontent.com/gerstung-lab/AML-multistage/HEAD/" + hits[0]
        dest = DEST / name
        print("downloading %s (%s) ..." % (name, hits[0]))
        dest.write_bytes(get(raw))
        got_sha, got_size = sha256(dest), dest.stat().st_size
        status = "OK" if got_sha == want_sha and got_size == want_size else "MISMATCH"
        print("%s %s: %d bytes, sha256 %s" % (status, name, got_size, got_sha[:16]))
        if status != "OK":
            print("  expected %d bytes, sha256 %s" % (want_size, want_sha))
            ok = False
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
