"""Bundle a run directory of soft_box_eps1.py outputs into one deterministic gzip JSON.

Each file is stored verbatim as text (so its SHA-256 can be re-checked against a commit record),
together with that SHA-256.  Standard library only.
  python -B -I collect.py RUNDIR OUT.json.gz [EXTRA_FILE ...]
RUNDIR must contain runs/*.json and logs/*.log; smoke runs are skipped.  EXTRA_FILE paths are
stored under their base name.
"""
import gzip, hashlib, io, json, sys
from pathlib import Path


def bundle(rundir, extras=()):
    rundir = Path(rundir)
    files = {}
    for sub, pat in (("runs", "*.json"), ("logs", "*.log"), ("logs", "*.txt")):
        for p in sorted((rundir / sub).glob(pat)):
            if p.name.startswith("smoke"):
                continue
            files[f"{sub}/{p.name}"] = p.read_text()
    for e in extras:
        files[Path(e).name] = Path(e).read_text()
    return {"schema": "qqbar-bridge-soft-box-check/run-bundle/1",
            "files": {k: {"sha256": hashlib.sha256(v.encode()).hexdigest(), "text": v} for k, v in sorted(files.items())}}


def write(obj, out):
    raw = (json.dumps(obj, indent=1, sort_keys=True) + "\n").encode()
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0, compresslevel=9) as g:
        g.write(raw)
    Path(out).write_bytes(buf.getvalue())


if __name__ == "__main__":
    rd, out, *extra = sys.argv[1:]
    if Path(out).exists():
        sys.exit(f"refusing to overwrite {out}")
    write(bundle(rd, extra), out)
