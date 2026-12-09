"""Build the two optional numerical libraries from their public sources (nothing binary is shipped).

  OneLOop  (A. van Hameren, GPL-3)   scalar one-loop integrals used by the production PV reduction
           source: the OneLOop tree inside https://github.com/SecretGmG/OneLOopBridge at commit 402bf0d (the
           commit the producer's binding was built from); its generator writes avh_olo.f90, whose sha256 is pinned.
           compiled exactly as that binding's build script does:  $FC -O -fPIC -c avh_olo.f90 ; $FC -shared
  COLLIER 1.2.9 (A. Denner, S. Dittmaier, L. Hofer, GPL-3)   independent tensor-integral cross-check only
           source: https://collier.hepforge.org/downloads/?f=collier-1.2.9.tar.gz (same bytes as the MG5_aMC 3.7.0
           vendored collier.tar.gz); compiled with the flags of its CMake Release build and wrapped by collier_wrap.f90
           (shipped here, the producer's wrapper source, byte-pinned).

  python -B external/build_externals.py --dest DIR [--fc gfortran] [--tarballs DIR] [--only oneloop]

DIR must not exist or be empty and must lie outside this package.  The tarballs are downloaded (or taken from
--tarballs, file names olb-402bf0d.tar.gz and collier-1.2.9.tar.gz) and checked against the pinned sha256 before
anything is unpacked.  The result is DIR/lib/{libavh_olo.so, libcollier.so, collier_wrap.so} and DIR/build.json
(compiler versions, commands, hashes).  Point the calculator at it with --ext DIR or PPTTH_EXT=DIR.
"""
import argparse
import hashlib
import json
import os
import shutil
import re
import subprocess
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
SOURCES = {
    "oneloop": {
        "file": "olb-402bf0d.tar.gz",
        "url": "https://github.com/SecretGmG/OneLOopBridge/archive/402bf0d70bfa2a9d8ae66b8251cc4395b7b5ab99.tar.gz",
        "sha256": "25f7bf9fe6722897e12f1fa0493400104c7f84945d4265f88d8281d6831d89b5",
        "generated_avh_olo_f90_sha256": "196e3533edf89746ae8bbf38cb98d9594f924aae1278b0831ea852a86e4f9fb8",
        "licence": "GPL-3.0 (OneLOop COPYING; OneLOopBridge LICENSE)",
    },
    "collier": {
        "file": "collier-1.2.9.tar.gz",
        "url": "https://collier.hepforge.org/downloads/?f=collier-1.2.9.tar.gz",
        "sha256": "98d14f638d6dda826303f24720715af8c23f1185ddaffd46533c61a92a7fcb54",
        "licence": "GPL-3.0 (COLLIER COPYING)",
    },
}
WRAPPER_SHA = "ffff45f576a9c5900fc5472d6813acb313587f151f06ef9a38ec3be1164df5b2"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def run(cmd, cwd, log):
    t0 = time.time()
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    log.append({"cmd": [str(c) for c in cmd], "cwd": str(cwd), "rc": r.returncode, "seconds": round(time.time() - t0, 2),
                "stderr_tail": r.stderr[-2000:]})
    if r.returncode:
        sys.stderr.write(r.stdout[-4000:] + r.stderr[-4000:])
        raise SystemExit(f"failed: {' '.join(map(str, cmd))}")
    return r.stdout


def fetch(name, dest, tarballs):
    s = SOURCES[name]
    out = dest / "src" / s["file"]
    out.parent.mkdir(parents=True, exist_ok=True)
    if tarballs:
        shutil.copyfile(Path(tarballs) / s["file"], out)
    else:
        req = urllib.request.Request(s["url"], headers={"User-Agent": "pp_tth-build-externals"})
        with urllib.request.urlopen(req, timeout=120) as r:
            out.write_bytes(r.read())
    if sha(out) != s["sha256"]:
        raise SystemExit(f"{name}: tarball sha256 {sha(out)} != pinned {s['sha256']}")
    root = dest / "src" / name
    with tarfile.open(out) as tf:
        tf.extractall(root, filter="data")
    (sub,) = [p for p in root.iterdir() if p.is_dir()]
    return sub


def build_oneloop(dest, fc, tarballs, log):
    src = fetch("oneloop", dest, tarballs) / "oneloop"
    cfg = (src / "Config").read_text().splitlines()
    cfg = [f"FC = {fc}" if line.startswith("FC") else line for line in cfg]
    (src / "Config").write_text("\n".join(cfg) + "\n")
    run([sys.executable, "-B", "create.py", "source"], src, log)
    got = sha(src / "avh_olo.f90")
    if got != SOURCES["oneloop"]["generated_avh_olo_f90_sha256"]:
        raise SystemExit(f"generated avh_olo.f90 sha256 {got} differs from the pinned source")
    run([fc, "-O", "-fPIC", "-c", "avh_olo.f90", "-o", "avh_olo.o"], src, log)
    lib = dest / "lib" / "libavh_olo.so"
    run([fc, "-shared", "-o", str(lib), "avh_olo.o"], src, log)
    return {"avh_olo_f90_sha256": got, "lib": lib.name, "lib_sha256": sha(lib)}


def build_collier(dest, fc, tarballs, log):
    """Compile every COLLIER source with the definitions (add_definitions: -Dcollierdd -DSING) and gfortran flags of its
    CMake Release build (no CMake/make needed).

    The source list is the one CMakeLists.txt names (src/**/*.F90 and the fixed-form src/**/*.F; interfaceAD.F90 is not
    part of it).  Fortran modules impose an order; files are compiled in repeated passes until all succeed."""
    src = fetch("collier", dest, tarballs)
    b = src / "build-pp_tth"
    b.mkdir()
    flags = ["-Dcollierdd", "-DSING", "-ffixed-line-length-132", "-fno-default-integer-8", "-O2", "-funroll-loops", "-ffast-math", "-fPIC",
             f"-J{b}", f"-I{b}"]
    todo = sorted(set(re.findall(r"(src/[^\s)]+\.F(?:90)?)\b", (src / "CMakeLists.txt").read_text())))
    if len(todo) != 32 or any(not (src / f).is_file() for f in todo):
        raise SystemExit(f"COLLIER: unexpected CMake source list ({len(todo)} files)")
    objs, passes = [], 0
    while todo:
        passes += 1
        left = []
        for f in todo:
            o = b / (f.replace("/", "_").rsplit(".", 1)[0] + ".o")
            r = subprocess.run([fc, *flags, "-c", f, "-o", str(o)], cwd=src, capture_output=True, text=True)
            (objs.append(str(o)) if r.returncode == 0 else left.append(f))
        if len(left) == len(todo):
            raise SystemExit(f"COLLIER: cannot compile {left[:3]}")
        todo = left
    log.append({"cmd": [fc, *flags, "-c", "<each CMakeLists.txt source>"], "cwd": str(src), "passes": passes, "objects": len(objs)})
    lib = dest / "lib" / "libcollier.so"
    run([fc, "-shared", "-o", str(lib), *sorted(objs)], b, log)
    wsrc = HERE / "collier_wrap.f90"
    if sha(wsrc) != WRAPPER_SHA:
        raise SystemExit("collier_wrap.f90 differs from the producer's wrapper source")
    wrap = dest / "lib" / "collier_wrap.so"
    run([fc, "-O2", "-fPIC", "-shared", f"-I{b}", str(wsrc), "-o", str(wrap), f"-L{dest / 'lib'}", "-lcollier",
         "-Wl,-rpath,$ORIGIN"], dest / "lib", log)
    return {"libcollier_sha256": sha(lib), "collier_wrap_sha256": sha(wrap), "wrapper_source_sha256": WRAPPER_SHA,
            "flags": flags[:8]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", required=True)
    ap.add_argument("--fc", default=os.environ.get("FC", "gfortran"))
    ap.add_argument("--tarballs", default=None)
    ap.add_argument("--only", choices=["oneloop", "collier"], default=None)
    a = ap.parse_args()
    dest = Path(a.dest).resolve()
    if dest == PKG or PKG in dest.parents:
        raise SystemExit("--dest must lie outside the package")
    if dest.exists() and any(dest.iterdir()):
        raise SystemExit("--dest must not exist or be empty")
    (dest / "lib").mkdir(parents=True, exist_ok=True)
    log = []
    info = {"fc": a.fc, "fc_version": subprocess.run([a.fc, "--version"], capture_output=True, text=True).stdout.splitlines()[0],
            "sources": SOURCES, "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    t0 = time.time()
    if a.only in (None, "oneloop"):
        info["oneloop"] = build_oneloop(dest, a.fc, a.tarballs, log)
    if a.only in (None, "collier"):
        info["collier"] = build_collier(dest, a.fc, a.tarballs, log)
    info["seconds"] = round(time.time() - t0, 1)
    info["commands"] = log
    (dest / "build.json").write_text(json.dumps(info, indent=1))
    print(json.dumps({k: v for k, v in info.items() if k not in ("commands", "sources")}, indent=1))


if __name__ == "__main__":
    main()
