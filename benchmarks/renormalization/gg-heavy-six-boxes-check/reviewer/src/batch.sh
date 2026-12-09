#!/usr/bin/env bash
# Reviewer production batch.  Run from pp_tth root:  EV=archived_500gev H1=5e-4 H2=1e-3 BASE="8 32 1.0" src/batch.sh
set -euo pipefail
RV=checks/native-campaign/post-maintenance-20261209T0909Z/heavy-six-boxes-review
FX=checks/native-campaign/maintenance-20261209/gg-heavy-six-boxes-independent-20261209T0500/fixture_events.json
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
NP=${NP:-96}
r() { local name=$1; shift; local s=$(date +%s); python3 -B $RV/src/run.py $FX $EV $RV/out/${EV}_$name.json $NP "$@" > $RV/logs/${EV}_$name.log 2>&1; echo "$name $(( $(date +%s)-s ))s $(tail -1 $RV/logs/${EV}_$name.log)"; }
# cheap controls at 4x16 lam 1
r c416_base 4 16 1.0
r c416_dropE2 4 16 1.0 --drop E2
r c416_dropdnum 4 16 1.0 --drop dnum
r c416_wrongsheet 4 16 1.0 --sheet -1
r c416_mu1 4 16 1.0 --mu2 1.0
r c416_furry 4 16 1.0 --colour uniform_f
r c416_hel 4 16 1.0 --pol helicity --perpol
# alternates and J_c
r a624_l1.0 6 24 1.0
r a624_l1.5 6 24 1.5
r jc624 6 24 1.0 --target jc
# displaced-mass reintegration at 6x24 lam 1
r fd_M+0 6 24 1.0
for h in $H1 $H2; do for k in -2 -1 1 2; do rel=$(python3 -c "print(f'{$k*$h:+.6g}')"); r "fd_M$rel" 6 24 1.0 --M $rel; done; done
# production
r best ${BASE}
echo DONE
