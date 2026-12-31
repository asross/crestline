#!/bin/bash
# Checks crest against the C++ HiGHS app (minutes; see "Verification tiers"
# in docs/porting.md): LP solves of check/instances with presolve on and
# off, MIPs at 200 nodes, the whole log of every check/instances/*.lp and
# two gzip models, and cli_compare.sh.
#   HIGHS_DIR=<HiGHS checkout> bench/quick_check.sh HIGHS_BIN CREST_BIN
# LP_ONLY=1: only the LPs, without presolve.
# Optional: MIPLIB_DIR (air05, neos17, ... .mps.gz) and PRIVATE_MIPS (model
# files of your own) add MIPs when present. Exit status 0 iff everything
# matches.
set -u
ab() { case $1 in /*) echo "$1";; *) echo "$PWD/$1";; esac; }
BENCH=$(ab "$(dirname "$0")")
ROOT=$(ab "${HIGHS_DIR:?set HIGHS_DIR to a HiGHS checkout}")
CPP=$(ab "$1"); CREST=$(ab "$2")
I=$ROOT/check/instances
MIPLIB=${MIPLIB_DIR:-/nonexistent}
fail=0
tmp=$(mktemp -d)
printf "threads = 1\nrandom_seed = 0\nmip_rel_gap = 0.01\nmip_max_nodes = 200\n" > $tmp/mip.opts
# crest with the C++ app's setting of its own options that change paths
{ cat $tmp/mip.opts; printf "mip_graph_lns_cost_perturbation = true\nmip_root_lp_devex_density = inf\nmip_symmetry_static_orbitopes = false\nmip_lp_scaling = true\nmip_graph_lns_flip_first = false\nmip_graph_lns_flip_memory = false\nmip_graph_lns_stall_nodes = 0\nmip_heuristic_min_gap_ratio = 0\nmip_lp_refactor_clock = false\nmip_graph_lns_deep_rounds = false\nmip_graph_lns_second_dive = false\nmip_graph_lns_light_lp = false\n"; } > $tmp/crest.opts
filt() { grep -E "iterations:|Objective value|Model status|^  Nodes|^  LP iterations|Primal bound|Dual bound"; }
n=0
for f in 25fv47 80bau3b greenbea perold stair afiro adlittle etamacro israel shell woodinfe gas11; do
  for o in "" "--presolve off"; do
    [ -n "${LP_ONLY:-}" ] && [ -z "$o" ] && continue
    a=$($CPP $o $I/$f.mps 2>&1 | filt); c=$($CREST $o $I/$f.mps 2>&1 | filt)
    n=$((n+1)); [ "$a" == "$c" ] || { echo "LP DIFF $f $o"; fail=1; }
  done
done
if [ -n "${LP_ONLY:-}" ]; then
  rm -rf $tmp; echo "quick_check: $n LPs compared without presolve, $( [ $fail = 0 ] && echo OK || echo FAILED )"; exit $fail
fi
for f in $MIPLIB/{air05,neos17,nu25-pr12,neos-911970,gen-ip002}.mps.gz ${PRIVATE_MIPS:-} $I/{egout,bell5,rgn}.mps; do
  [ -f "$f" ] || continue
  a=$($CPP --options_file $tmp/mip.opts "$f" 2>&1 | filt); c=$($CREST --options_file $tmp/crest.opts "$f" 2>&1 | filt)
  n=$((n+1)); [ "$a" == "$c" ] || { echo "MIP DIFF $(basename $f)"; fail=1; }
done
# The LP files (LPs, QPs, MIPs, semi-variables) and gzip-compressed
# models, the whole output compared (times masked)
mask() { sed -E 's/[0-9]+(\.[0-9]+)?(e[-+][0-9]+)?s( |$)/Ts\3/g; s/(hash: )[0-9a-f]+/\1H/; s/^Running Crestline [^ ]+ \(Rust port of HiGHS ([^)]+)\)/Running HiGHS \1/; /[Tt]ime|Timing|integral|%\)|Total|^ +[0-9.]+ \(/{ s/[0-9][0-9.e+-]*/N/g; s/ +/ /g; }'; }
gzip -c $I/25fv47.mps > $tmp/25fv47.mps.gz
gzip -c $I/qptestnw.lp > $tmp/qptestnw.lp.gz
for f in $I/*.lp $tmp/25fv47.mps.gz $tmp/qptestnw.lp.gz; do
  for o in "" "--presolve off"; do
    a=$(cd $tmp && $CPP $o --options_file mip.opts "$f" 2>&1 | mask)
    c=$(cd $tmp && $CREST $o --options_file crest.opts "$f" 2>&1 | grep -vE "^Set option (mip_graph_lns_cost_perturbation|mip_root_lp_devex_density|mip_symmetry_static_orbitopes|mip_lp_scaling|mip_graph_lns_flip_first|mip_graph_lns_flip_memory|mip_graph_lns_stall_nodes|mip_heuristic_min_gap_ratio|mip_lp_refactor_clock|mip_graph_lns_deep_rounds|mip_graph_lns_second_dive|mip_graph_lns_light_lp)" | mask)
    n=$((n+1)); [ "$a" == "$c" ] || { echo "DIFF $(basename $f) $o"; diff <(echo "$a") <(echo "$c") | head -10; fail=1; }
  done
done
rm -rf $tmp
bash "$BENCH/cli_compare.sh" "$CPP" "$CREST" || fail=1
echo "quick_check: $n solves compared, $( [ $fail = 0 ] && echo OK || echo FAILED )"
exit $fail
