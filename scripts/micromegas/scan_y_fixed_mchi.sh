#!/bin/bash
# Relic density / sigma v vs m_chi for the stored run_* benchmarks (MINPAR 13 = m_chi, 14 = y).
MO=~/HEP/micromegas_7.1.1/THDMaI; SP=~/HEP/SPheno-4.0.8/bin/SPhenoTHDMaI
OUT=~/Github/thdma-de-portal/results/dm_scan_v4_fix; mkdir -p $OUT/work
for base in run_185 run_240 run_600; do
 for m in 100 300; do for y in 0.01 0.02 0.03 0.05 0.07 0.1 0.15 0.2 0.3 0.5 0.7 1.0 1.5 2.0 3.0; do
  d=$OUT/work/${base}_y${y}_m$m; mkdir -p $d; cd $d
  awk -v m=$m -v y=$y '/^Block/{b=$2} b=="MINPAR"&&$1==13{printf "   13    %.8E   # m_chi\n",m;next} b=="MINPAR"&&$1==14{printf "   14    %.8E   # y_chi\n",y;next} {print}' $MO/$base/LesHouches.in > LesHouches.in.THDMaI
  timeout 300 $SP LesHouches.in.THDMaI > sp.log 2>&1
  [ -f SPheno.spc.THDMaI ] || { echo "$base $y $m SPHENO_FAIL" >> $OUT/summary.txt; continue; }
  timeout 900 $MO/main_test > mo.log 2>&1
  echo "$base $y $m $(grep -o 'Omega_h2=[^ ]*' mo.log) $(grep -o 'sigmav_today=[^ ]*' mo.log)" >> $OUT/summary.txt
 done; done
done
echo DONE >> $OUT/summary.txt
