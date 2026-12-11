#!/usr/bin/env bash
# redacted copy (sha256 of the original: 670fa2c04fd215cc1be37f7ea33e86b2e23d9cb543ca1b6bc9768d5fe15416e6); redaction rule: a path under a private file-system root -> '<private path>' | the producer's private working directory name -> '<producer directory>'; the reviewer's -> '<review directory>'; any other directory of the campaign's private checks tree -> '<private directory>'; the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the reviewer's two-letter account label -> 'reviewer' ('account <label>' -> 'independent account'; lower-case forms in names: '<label>-review/' -> 'independent-review/', '<label>long' -> 'revlong', '<label>-wp3...' build-cache names -> '<private path>'); any other account label -> 'another account' | the at-sign -> ' at '
# usage: run.sh <label> <outfile> <args...> ; logs rusage (bash time) to logs/rusage.log, pinned to cores 0-7
label=$1; out=$2; shift 2
B=<private path>
TIMEFORMAT="$label user=%U sys=%S wall=%R"
{ time taskset -c 0-7 "$B" "$ at " > "$out" ; } 2>> logs/rusage.log
tail -1 logs/rusage.log
