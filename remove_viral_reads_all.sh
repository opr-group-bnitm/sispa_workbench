#!/usr/bin/env bash
#
# Run remove_viral_reads.py on every dataset in data/raw_data/.
#
# Each dataset is cleaned in turn with --keep-viral --discard-vimop: the reads
# of the viruses vimop found become organisms, and the vimop run is deleted
# once the cleaned run is written. A dataset that already has a cleaned run in
# output/background_fastqs/ is skipped and one that fails is reported at the
# end, so the loop can be interrupted and started again.
#
# Usage:
#   ./remove_viral_reads_all.sh                      # every dataset in data/raw_data/
#   ./remove_viral_reads_all.sh BOV-6760 BOV-6763    # only these
#   DRY_RUN=1 ./remove_viral_reads_all.sh            # print what would run
#   FORCE=1 ./remove_viral_reads_all.sh              # redo datasets that are already done
#   ARGS="--min-recovery 70" ./remove_viral_reads_all.sh
#
# Each dataset's output is also written to output/logs/remove_viral/<dataset>.log.
# vimop takes roughly an hour per dataset, so expect this to run for days over
# a large table; it picks up where it left off. To leave it running:
#   nohup ./remove_viral_reads_all.sh </dev/null > run.log 2>&1 &

set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RAW_DIR="${RAW_DIR:-${SISPA_DATA_DIR:-$HERE/data}/raw_data}"
OUT_DIR="${SISPA_OUTPUT_DIR:-$HERE/output}"
BACKGROUNDS="$OUT_DIR/background_fastqs"
LOG_DIR="${LOG_DIR:-$OUT_DIR/logs/remove_viral}"
DRY_RUN="${DRY_RUN:-0}"
FORCE="${FORCE:-0}"
ARGS="${ARGS:-}"
REMOVE="${REMOVE:-$HERE/remove_viral_reads.py}"

[[ -d "$RAW_DIR" ]] || { echo "ERROR: no $RAW_DIR" >&2; exit 1; }
[[ -x "$REMOVE" ]] || { echo "ERROR: $REMOVE is not executable" >&2; exit 1; }
mkdir -p "$LOG_DIR"

# the datasets to do: the arguments, or every folder in data/raw_data/
datasets=()
if [[ $# -gt 0 ]]; then
  datasets=("$@")
else
  for path in "$RAW_DIR"/*/; do
    [[ -d "$path" ]] || continue                 # no folders at all
    name="$(basename "$path")"
    [[ "$name" == .* ]] || datasets+=("$name")   # skip .done and the like
  done
fi
[[ ${#datasets[@]} -gt 0 ]] || { echo "nothing to do: no dataset folders in $RAW_DIR"; exit 0; }

has_fastq() {  # any .fastq/.fq, optionally .gz, below the dataset folder
  [[ -n "$(find "$1" -type f \
       \( -name '*.fastq' -o -name '*.fq' -o -name '*.fastq.gz' -o -name '*.fq.gz' \) \
       -not -name '.*' -print -quit 2>/dev/null)" ]]
}

done_ids=() failed_ids=() skipped_ids=()
echo "[plan] ${#datasets[@]} dataset(s) from $RAW_DIR"

for id in "${datasets[@]}"; do
  cleaned="$BACKGROUNDS/${id}_no_viral.fastq.gz"
  if [[ ! -d "$RAW_DIR/$id" ]]; then
    echo "[skip] $id: no $RAW_DIR/$id"
    skipped_ids+=("$id"); continue
  fi
  if ! has_fastq "$RAW_DIR/$id"; then
    echo "[skip] $id: no FASTQ files yet (download it first)"
    skipped_ids+=("$id"); continue
  fi
  if [[ -e "$cleaned" && "$FORCE" != "1" ]]; then
    echo "[skip] $id: $cleaned exists (FORCE=1 to redo it)"
    skipped_ids+=("$id"); continue
  fi

  cmd=("$REMOVE" "$id" --keep-viral --discard-vimop)
  [[ "$FORCE" == "1" ]] && cmd+=(--force)
  [[ -n "$ARGS" ]] && cmd+=($ARGS)   # unquoted on purpose: ARGS holds several options

  if [[ "$DRY_RUN" == "1" ]]; then
    echo "[dry-run] ${cmd[*]}"
    continue
  fi

  echo "[run]  $(date '+%F %T') $id"
  # </dev/null: a background job that reads the terminal is stopped with SIGTTIN
  if "${cmd[@]}" </dev/null 2>&1 | tee "$LOG_DIR/$id.log"; then
    echo "[ok]   $id -> $cleaned"
    done_ids+=("$id")
  else
    echo "[FAIL] $id: see $LOG_DIR/$id.log" >&2
    failed_ids+=("$id")
  fi
done

[[ "$DRY_RUN" == "1" ]] && exit 0

echo
echo "==== summary ===="
echo "cleaned: ${#done_ids[@]}   skipped: ${#skipped_ids[@]}   failed: ${#failed_ids[@]}"
if [[ ${#failed_ids[@]} -gt 0 ]]; then
  echo "failed: ${failed_ids[*]}"
  echo "        rerun this script to try them again"
  exit 1
fi
