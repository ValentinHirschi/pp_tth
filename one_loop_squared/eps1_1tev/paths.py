"""Path roots of the eps1_1tev package (the only change made to the campaign scripts).

ROOT        the pp_tth repository (tracked public inputs, read only)
SECDEC_DIR  the public evaluator one_loop_squared/physical_box_pentagon/secdec1l.py (byte-identical to the
            campaign copy src/secdec1l_da81c79.py, SHA-256 02a26f60...)
CAMP        the work directory holding results/ (materialized fixtures and every output). It is taken from
            EPS1_1TEV_WORKDIR, which release_eps1_1tev.py sets to a fresh temporary directory, so no module writes
            into the tracked tree. In the private campaign CAMP was the campaign directory and ROOT its snapshot of
            origin/main da81c79; every public input read here is byte-identical at da81c79 and at this commit
            (fixtures/origin.json -> public_inputs_identical).
mpmath      elementary.py, heldout.py and sample_refit.py need mpmath (the campaign used a read-only mpmath 1.4.1).
            mpmath_path() returns EPS1_MPMATH_PATH (a site-packages directory) or this directory (then a normal `import mpmath`
            is attempted). Without mpmath those three steps are reported as skipped and their frozen outputs are
            only hash-checked.
"""
import hashlib
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SECDEC_DIR = ROOT / "one_loop_squared/physical_box_pentagon"
ENGINE_SHA256 = "f9c144d44ef8ed8a2afcbfe77642d2b663487c1751524c363f9268a00b1c94e0"   # indep_dimshift_engine.py


def workdir():
    v = os.environ.get("EPS1_1TEV_WORKDIR")
    if not v:
        raise SystemExit("EPS1_1TEV_WORKDIR is not set: run through one_loop_squared/eps1_1tev/release_eps1_1tev.py "
                         "(or set it to a scratch directory containing results/)")
    return Path(v).resolve()


def mpmath_path():
    # the callers append the result to sys.path; HERE (already on it) keeps an unset variable harmless
    return os.environ.get("EPS1_MPMATH_PATH") or str(HERE)


def sha_or_absent(p):
    p = Path(p)
    return hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else "not shipped (see fixtures/origin.json)"
