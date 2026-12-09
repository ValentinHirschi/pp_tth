#!/usr/bin/env bash
# usage: src/validate_many.sh MASK OBJDIR OUTDIR PARALLEL WID...   (resumable)
cd "$(dirname "$0")/.."
source src/env.sh
export RANK3_MASK=$1 PY; objdir=$2; out=$3; par=$4; shift 4
mkdir -p $out
printf '%s\n' "$@" | xargs -P $par -I{} sh -c "[ -f $out/{}.json ] || $PY src/validate3.py $objdir/{}.json.gz $out/{}.json > $out/{}.out 2> $out/{}.log"
python3 -B - "$out" "$@" <<'PY'
import json, sys
from pathlib import Path
out = Path(sys.argv[1]); ok = bad = 0; missing = []
for w in sys.argv[2:]:
    f = out / f"{w}.json"
    if not f.exists(): missing.append(w); continue
    d = json.loads(f.read_text()); ok += d["all_hard_checks_passed"]; bad += not d["all_hard_checks_passed"]
print(json.dumps({"passed": ok, "failed": bad, "missing": missing}))
PY
