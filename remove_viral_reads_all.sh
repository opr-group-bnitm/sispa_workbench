#!/usr/bin/env bash
#
# Run remove_viral_reads.py on every dataset in data/raw_data/.
#
#   ./remove_viral_reads_all.sh
#   nohup ./remove_viral_reads_all.sh </dev/null > output/logs/remove_viral_all.log 2>&1 &
#
# Datasets that already have a cleaned run in output/background_fastqs/ are
# skipped, so the loop can be interrupted and started again, and a dataset that
# fails does not stop the others. Grep the output for [FAIL] afterwards.

set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

for dir in data/raw_data/*/; do
    id="$(basename "$dir")"
    fastqs=("$dir"*.fastq.gz)

    if [[ -e "output/background_fastqs/${id}_no_viral.fastq.gz" ]]; then
        echo "[skip] $id: already done"
        continue
    fi
    if [[ ! -e "${fastqs[0]}" ]]; then
        echo "[skip] $id: no .fastq.gz"
        continue
    fi

    echo "[run]  $(date '+%F %T') $id"
    # </dev/null: a background job that reads the terminal is stopped with SIGTTIN
    ./remove_viral_reads.py "${fastqs[@]}" --discard-vimop --keep-viral </dev/null || echo "[FAIL] $id"
done
