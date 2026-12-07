#!/usr/bin/env bash
# Launch control C56-3's 21 partitions in parallel, plus the specificity screen.
#
# WHY THIS SCRIPT EXISTS. One partition of stage 63 costs about 707 s and there
# are 21 of them, and the specificity screen's background pass costs about
# 21 min. The agent sandbox reaps a background job at about 700 s and caps a
# foreground call at 600 s, so neither job can finish inside it. This runs them
# in the user's own shell, where they are not reaped, and the user can watch or
# stop them.
#
# NOTHING PRE-REGISTERED CHANGES. Stage 63 takes a partition index and writes one
# partial per partition; every draw's seed is seed_base + 1000 * partition_index
# + draw_index + a per-distribution offset, so splitting by partition is
# bit-identical to one sequential run. code/63r_c56_3_reduce.py then assembles
# the 21 partials and performs the pre-registered adjudication.
set -u
cd /path/to/project2 || exit 2
mkdir -p logs results/63_c56_3_random_allocation/partials

echo "=== $(date -u +%FT%TZ)  32 cores, one BLAS thread per worker"

# the specificity screen first, so its ~21 min overlaps the control
if [ ! -f results/65_mismatch_specificity/MISMATCH_SCREEN.json ]; then
  echo "launching the specificity screen (stage 65)"
  python3 -u code/65_mismatch_specificity_screen.py > logs/stage65.log 2>&1 &
else
  echo "stage 65 artifact already present, skipping"
fi

echo "launching 21 partitions of control C56-3 (stage 63)"
for i in $(seq 0 20); do
  if [ -f "results/63_c56_3_random_allocation/partials/partition_$(printf '%02d' "$i").json" ]; then
    echo "  partition $i already done"
    continue
  fi
  python3 -u code/63_c56_3_random_allocation.py "$i" \
      > "logs/stage63_p$(printf '%02d' "$i").log" 2>&1 &
done

echo "waiting for every worker ..."
wait
echo "=== $(date -u +%FT%TZ)  all workers finished"

n=$(ls results/63_c56_3_random_allocation/partials/*.json 2>/dev/null | wc -l)
echo "partials present: $n of 21"
if [ "$n" -eq 21 ]; then
  echo "reducing ..."
  python3 -u code/63r_c56_3_reduce.py 2>&1 | tee logs/stage63_reduce.log
else
  echo "NOT reducing: $n of 21 partials. Look at logs/stage63_p*.log for the ones that failed."
  grep -l "Traceback\|refusing" logs/stage63_p*.log 2>/dev/null | head
fi

if [ -f results/65_mismatch_specificity/MISMATCH_SCREEN.json ]; then
  echo "stage 65 artifact written"
else
  echo "stage 65 did NOT write its artifact; see logs/stage65.log"
  tail -3 logs/stage65.log 2>/dev/null
fi
echo "=== done"
