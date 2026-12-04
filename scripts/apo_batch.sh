#!/usr/bin/env bash
# Run one frozen cohort and materialize its independently qualified index.
set -euo pipefail
umask 077
[[ $# == 2 ]] || { echo 'usage: apo_batch.sh check|run|consume BATCH' >&2; exit 2; }
mode=$1
batch=$2
[[ $batch =~ ^(natural_(0[1-9]|10)|part_[0-9]{6}|smoke)$ ]] || exit 2
case "$mode" in check|run|consume) ;; *) exit 2;; esac
: "${APO_RUNS:?}" "${APO_FREEZE:?}" "${APO_POLICY:?}" "${APO_POOL:?}" "${APO_CACHE:?}" "${APO_CACHE_BEFORE:?}"
: "${APO_PYTHON:?}" "${APO_REVIEW_PYTHON:?}" "${APO_SCORER:?}" "${APO_SCORER_SHA256:?}"
code=$(cd "$(dirname "$0")/.." && pwd)
export PYTHONPATH="$code/src" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
run="$APO_RUNS/$batch"
release=("$APO_REVIEW_PYTHON" -B "$code/scripts/apo_batch_release.py")
if [[ $mode == consume ]]; then exec "${release[@]}" consume "$run"; fi
"$APO_PYTHON" -B "$code/scripts/apo_batch_release.py" check "$APO_FREEZE" "$batch" "$APO_POLICY"
[[ -x $APO_REVIEW_PYTHON && -f $APO_SCORER && $(sha256sum "$APO_SCORER" | cut -d' ' -f1) == "$APO_SCORER_SHA256" ]]
if [[ $mode == check ]]; then exit 0; fi
mkdir -p -- "$APO_RUNS"
"$APO_PYTHON" -B "$code/scripts/apo_c_ordinary_dispatch.py" "$run" --freeze "$APO_FREEZE" --batch "$batch" \
  --policy "$APO_POLICY" --shared-pool "$APO_POOL" --cache-runs "$APO_CACHE" --cache-before "$APO_CACHE_BEFORE" \
  --workers 8 --fetch-workers 4 --candidate-limit 256 --coordinate-revisions "${APO_COLD_LIMIT:-128}" \
  --attempts 2 --fetch-seconds 90 --discovery-seconds 1800 --dispatch-seconds 14400
review="$run/ordinary_independent_review.json"
"${release[@]}" review "$run" "$APO_SCORER" "$APO_SCORER_SHA256" "$review"
"${release[@]}" release "$run" "$review" "$(sha256sum "$review" | cut -d' ' -f1)"
