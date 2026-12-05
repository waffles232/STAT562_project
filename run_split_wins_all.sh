#!/bin/bash
# Split wins: run the nine scenarios one after another (each uses all but one core).
#   bash run_split_wins_all.sh
# Order: the brief asks for 1, 9, 2, 6, 7, 3, 4, 5, 8. Scenario 9 is moved to the
# end because its timing test showed it needs about six hours (384 settings at
# K = 50), more than all the others together; run second it would hold back
# every other result. Replication counts come from the 50-replication timing
# tests (Dec 5, 2026): 2,000 where cheap, 1,000 for the costly scenarios 2, 8, 9.
# A killed run resumes: each script reuses its finished per-setting part files.
cd "$(dirname "$0")" || exit 1
run() {  # run <scenario> <reps>
  echo "$(date '+%F %T') start s$1 reps=$2" >> results/split_wins_queue.log
  Rscript "run_s$1.R" "$2" > "results/s$1_$2.log" 2>&1
  echo "$(date '+%F %T') end   s$1 exit=$?" >> results/split_wins_queue.log
}
run 1 2000
run 2 1000
run 6 2000
run 7 2000
run 3 2000
run 4 2000
run 5 2000
run 8 1000
run 9 1000
echo "$(date '+%F %T') queue finished" >> results/split_wins_queue.log
