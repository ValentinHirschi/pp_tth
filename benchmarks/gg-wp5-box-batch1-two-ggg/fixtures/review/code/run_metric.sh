#!/usr/bin/env bash
# all metric host integrations (pylink QMC, epsrel 1e-5, wall 150 s each, 4 threads)
cd "$(dirname "$0")"
O=../out/psd-metric
for f in D0466_archived D0477_archived D0494_archived D0505_archived D0464_archived D0471_archived D0159_archived D0160_archived D0165_archived D0166_archived \
         D0505_authors1tev D0494_authors1tev D0159_authors1tev D0165_authors1tev D0466_archived_metric_ggg_mixed D0159_archived_metric_ggg_mixed; do
  case $f in *ggg_mixed) fit=../out/fits/$f.json;; *) fit=../out/fits/${f}_metric.json;; esac
  ./py integ_pl.py $fit $O 1e-5 150 4 2>&1 | grep -E "^done|Error|error|Traceback|sign" | head -5
done
