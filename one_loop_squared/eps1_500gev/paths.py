"""Path roots of the eps1_500gev package.

ROOT    the pp_tth repository (tracked public inputs, read only)
CAMP    the work directory holding results/ (materialized fixtures and every output). It is taken from
        EPS1_WORKDIR, which release_eps1.py sets to a fresh temporary directory, so no module writes into
        the tracked tree. In the private campaign CAMP was the campaign directory and ROOT its
        `git archive` snapshot of 806e96a; the public inputs used are byte-identical at this commit.
"""
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SECDEC_DIR = ROOT / "one_loop_squared/physical_box_pentagon"


def workdir():
    v = os.environ.get("EPS1_WORKDIR")
    if not v:
        raise SystemExit("EPS1_WORKDIR is not set: run through one_loop_squared/eps1_500gev/release_eps1.py "
                         "(or set it to a scratch directory containing results/)")
    return Path(v).resolve()
