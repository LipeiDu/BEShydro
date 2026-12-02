#!/bin/bash
# Usage: ./run.sh [num_threads] [config_dir] [output_dir]
export OMP_NUM_THREADS=${1:-4}
CONFIG=${2:-rhic-conf}
OUTPUT=${3:-output}
mkdir -p "$OUTPUT"
echo "Threads: $OMP_NUM_THREADS, config: $CONFIG/, output: $OUTPUT/"
./beshydro --config "$CONFIG" --output "$OUTPUT" --hydro
