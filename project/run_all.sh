#!/usr/bin/env bash
set -e

# Output files
OUT="results.csv"
ANALYSIS_OUT="analysis.csv"

# Instances your professor cares about
INSTANCES=("berlin52" "d198" "pr439" "pr1002")

# Process counts for MPI runs
PROCS=(2 4 8)

echo "tag,mode,instance,P,best_length,error_percent,time_seconds" > "$OUT"

for ins in "${INSTANCES[@]}"; do
  tsp_path="tsplib-master/${ins}.tsp"
  echo "=== Running instance ${ins} ==="

  # Serial run (P=1)
  ./tsp_serial "$tsp_path" | grep '^RESULT' >> "$OUT"

  # Parallel runs
  for p in "${PROCS[@]}"; do
    echo "  -> MPI with P=${p}"
    mpirun -np "$p" ./tsp_mpi "$tsp_path" | grep '^RESULT' >> "$OUT"
  done
done

echo "All raw results written to $OUT"

# Run analysis script to compute speedup & efficiency
./analyze_results.py "$OUT" > "$ANALYSIS_OUT"
echo "Analysis with speedup/efficiency written to $ANALYSIS_OUT"