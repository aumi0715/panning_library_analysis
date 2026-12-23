#!/usr/bin/env bash
# Reproduce every value plotted in Figure 5, starting from the deposited reads.
set -euo pipefail
cd "$(dirname "$0")"

RAW="${1:?usage: ./run_all.sh <directory holding the deposited fastq archives>}"
PREP=results/prep
mkdir -p "$PREP"

for s in mouse_M1_0 mouse_M1_1 mouse_M1_2 mouse_M1_3 \
         mouse_M2_0 mouse_M2_1 mouse_M2_2 mouse_M2_3; do
    echo "--- $s"
    python3 src/preprocess.py --sample "$s" --raw-dir "$RAW" --out-dir "$PREP" \
        --seed 1 --n 1000000 --threads 4
done

python3 src/fig5.py --prep-dir "$PREP" --out-dir results
