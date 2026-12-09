#!/bin/sh
# Full derivation of the package from the pinned public inputs (standard-library Python 3 only).
#   sh run.sh            regenerate census.json, forms.json, results.json, anchors.json and run the quick verification
# Bytecode is not written (-B); nothing outside this directory is modified.
set -eu
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
$PY -B census.py
$PY -B derive.py
$PY -B analyse.py
$PY -B anchors.py
$PY -B verify.py
