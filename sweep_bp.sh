#!/bin/zsh
# Bound-pairs sweep: NEW (default, LP-LP => bound pairs ON) vs KILLSW
# (HBS_BOUND_PAIRS=0, slack encoding) on ~20 instances.
# Reports: status, objective, wall time, presolved model size.
BIN=./build/bin/highs-bilevel
CCLW=/Users/work/Development/Repositories/bobilib/collection/interdiction/knapsack-interdiction/cclw
LOCAL=check/bilevel/instances
TL=60

INSTS=(
  $CCLW/interdiction40-1 $CCLW/interdiction40-3 $CCLW/interdiction40-5
  $CCLW/interdiction40-7 $CCLW/interdiction40-9
  $CCLW/interdiction45-1 $CCLW/interdiction45-3 $CCLW/interdiction45-5
  $CCLW/interdiction45-7 $CCLW/interdiction45-9
  $CCLW/interdiction50-1 $CCLW/interdiction50-3
  $LOCAL/benchmark-interdiction/general20-20-10-20-20-4
  $LOCAL/benchmark-interdiction/general20-20-20-20-20-2
  $LOCAL/benchmark-interdiction/hp1.dat-100
  $LOCAL/benchmark-interdiction/interdiction55-10
  $LOCAL/benchmark-mixed-integer/bmilplib_110_10
  $LOCAL/benchmark-mixed-integer/bmilplib_410_8
  $LOCAL/benchmark-pure-integer/T1-6-2
  $LOCAL/benchmark-pure-integer/miblp_20_20_50_0110_15_5
  $LOCAL/benchmark-network-interdiction/tree-25_1-3-3_001
  $LOCAL/benchmark-network-interdiction/rndgraph-25_1-3-3_002
)

runone() {  # $1=env-prefix  $2=instance
  local out
  out=$(env $1 $BIN -i $2 -t $TL 2>&1)
  local st=$(echo $out | grep -E "^  Status" | head -1 | sed 's/.*Status *//')
  local obj=$(echo $out | grep -E "^  Primal bound" | head -1 | awk '{print $3}')
  local tim=$(echo $out | grep -E "^  Timing" | head -1 | awk '{print $2}')
  local size=$(echo $out | grep -A 2 "Solving MIP model with" | tail -2 | awk '{print $1}' | paste -sd x -)
  echo "$st|$obj|$tim|$size"
}

echo "instance | new_status new_obj new_time new_size | old_status old_obj old_time old_size"
for inst in $INSTS; do
  b=$(basename $inst)
  n=$(runone "" $inst)
  o=$(runone "HBS_BOUND_PAIRS=0" $inst)
  echo "$b | ${n//|/ } | ${o//|/ }"
done
