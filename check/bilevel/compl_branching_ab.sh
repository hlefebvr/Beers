#!/bin/bash
# Bit-identity A/B for complementarity branching (mip/HighsComplementarityBranching).
#
# Runs one highs-bilevel binary over the vendored benchmark instances for every
# branching rule (-b max-product|pseudocost|probe|maxminviolation), the
# lambda-cleanup veto re-rank, and three configs (defaults; -C none -P off;
# the same with HBS_BRANCH_LEVERAGE_FRAC=0 so leverage promotion fires), all
# at -j 1 --seed 0 with a node cap.  One summary line per run: status, primal
# and dual bound, nodes, number of HBS_BRANCH_TRACE decisions and a hash of
# them, lambda-cleanup picks-changed, and whether leverage pairs were
# published.  Run it for two builds and diff the summaries: a selection
# refactor must leave them identical.  With EXTRA_POLICY=1 every rule also
# runs by name (mip_complementarity_branching_policy) as "pol-<rule>", which
# must match the int-rule arm.
#
# The trace hash ignores the s= field of row-pair picks: before the refactor
# it printed a stale column index there.
#
# usage: compl_branching_ab.sh <highs-bilevel binary> <outdir>
BIN=$1; OUT=$2
[ -n "$BIN" ] && [ -n "$OUT" ] || { sed -n 2,19p "$0"; exit 1; }
mkdir -p "$OUT"
I="$(cd "$(dirname "$0")" && pwd)/instances"
INST="benchmark-pure-integer/T1-6-2 benchmark-interdiction/hp1.dat-100 benchmark-interdiction/interdiction55-10 benchmark-mixed-integer/bmilplib_110_10 benchmark-mixed-integer/bmilplib_410_8 benchmark-pure-integer/miblp_20_20_50_0110_15_5 benchmark-interdiction/general20-20-20-20-20-2 benchmark-interdiction/general20-20-10-20-20-4 benchmark-network-interdiction/tree-25_1-3-3_001 benchmark-network-interdiction/rndgraph-25_1-3-3_002"
run() { # tag inst extra...
  local tag=$1 inst=$2; shift 2
  local b=$(basename $inst)
  local f=$OUT/$b.$CFG.$tag
  HBS_LAMBDA_CLEANUP_STATS=1 HBS_PROBE_TRACE=1 HBS_BRANCH_TRACE=1 timeout 900 $BIN -i $I/$inst -j 1 --seed 0 -t 600 --highs-option mip_max_nodes=3000 $CFGARGS "$@" > $f.out 2> $f.err
  local st=$(grep -m1 -E '^\s*Status\s' $f.out | sed 's/^ *Status *//')
  local pb=$(grep -m1 -E '^\s*Primal bound\s' $f.out | awk '{print $3}')
  local db=$(grep -m1 -E '^\s*Dual bound\s' $f.out | awk '{print $3}')
  local nd=$(grep -m1 -E '^\s*Nodes\s' $f.out | awk '{print $2}')
  local nt=$(grep -c '^\[btrace\]' $f.err)
  # normalise: s is only meaningful for column-pair picks
  local th=$(grep '^\[btrace\]' $f.err | awk '{ if ($5 != "row=-1") $4="s=-1"; print }' | sha1sum | cut -c1-10)
  local pc=$(grep -o 'picks-changed=[0-9]*' $f.out | head -1)
  local lev=$(grep -c '^\[probe-lev\]' $f.err)
  printf "%-26s %-6s %-16s %-10s %-15s %-15s %6s %6s %s %s lev=%s\n" "$b" "$CFG" "$tag" "$st" "$pb" "$db" "$nd" "$nt" "$th" "${pc:-picks-changed=NA}" "$lev" >> $OUT/summary.txt
}
: > $OUT/summary.txt
declare -A CONFIGS=( [def]="" [bare]="-C none -P off" [lev]="-C none -P off" )
for CFG in def bare lev; do
  CFGARGS=${CONFIGS[$CFG]}
  if [ $CFG = lev ]; then export HBS_BRANCH_LEVERAGE_FRAC=0.0; else unset HBS_BRANCH_LEVERAGE_FRAC; fi
  for inst in $INST; do
    for r in max-product pseudocost probe maxminviolation; do run $r $inst -b $r; done
    HBS_LAMBDA_CLEANUP_RANK=veto run veto $inst
    if [ -n "$EXTRA_POLICY" ]; then
      for p in max-product pseudocost probe maxminviolation; do
        run pol-$p $inst --highs-option mip_complementarity_branching_policy=$p
      done
    fi
  done
done
