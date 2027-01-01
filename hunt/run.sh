#!/bin/bash
# run.sh K N THREADS: job K of N: every N-th line "MODEL SEED" of tasks.txt with the traced build. An alarm: something excluded the known optimum. out/ gets the logs with one
K=$1; N=$2; TH=$3; mkdir -p out m; B=$PWD/target/release/crest
awk -v k=$K -v n=$N 'NR%n==k' hunt/tasks.txt | while read -r m s; do
  if [ ! -f m/$m.txt ]; then
    curl -sfL --retry 3 -o m/$m.mps.gz https://miplib.zib.de/WebData/instances/$m.mps.gz || { echo "$m: no model"; continue; }
    for i in $(curl -sfL https://miplib.zib.de/instance_details_$m.html | grep -o "downloads/solutions/$m/[0-9]*/" | grep -o '[0-9]*/$' | tr -d / | sort -rn | uniq); do
      curl -sfL --retry 3 -o m/$m.sol.gz https://miplib.zib.de/downloads/solutions/$m/$i/$m.sol.gz && break; done
    gunzip -f m/$m.sol.gz 2>/dev/null && python3 hunt/solx.py m/$m.mps.gz m/$m.sol > m/$m.txt 2> m/$m.info; echo "$m: $(tr '\n' ' ' < m/$m.info)"
  fi
  printf 'threads = %s\nrandom_seed = %s\ntime_limit = 400\nmip_detect_symmetry = false\n' $TH $s > o
  DBGREJECT=1 DBGSOLFILE=m/$m.txt timeout 700 $B --options_file o m/$m.mps.gz > log 2>&1; r=$?
  a=$(grep -E '^ALARM|^REACHED|panicked' log | head -1 | cut -c1-200)
  echo "$m seed $s exit $r: $a $(grep -E '^  (Status|Primal bound|Dual bound|Nodes|Timing)' log | tr -s ' ' | tr '\n' ' ')"
  grep -A2 -E '^FLOOR WRONG' log | cut -c1-1500 | head -6
  echo "   $(grep -E '^ROW ERRORS|^CUT ERRORS' log | sed 's/LP infeasibility proof/proof/' | tr '\n' ';' | cut -c1-700)"
  case "$a" in ALARM*|*panicked*) cp log out/$m-$s.txt; grep -E '^DETAIL|^CUTGEN|^   base|^  true|^  \(col|^BEFORE' log | cut -c1-3000;; esac
done
