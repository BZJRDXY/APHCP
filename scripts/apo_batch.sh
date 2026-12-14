#!/usr/bin/env bash
# Run one frozen cohort and materialize its independently qualified index.
set -euo pipefail
umask 077
[[ $# -ge 2 ]] || { echo 'usage: apo_batch.sh check|run|consume|consume-available BATCH [consume options]' >&2; exit 2; }
mode=$1
batch=$2
[[ $batch =~ ^(natural_(0[1-9]|10)|part_[0-9]{6}|smoke)$ ]] || exit 2
case "$mode" in check|run|consume|consume-available) ;; *) exit 2;; esac
: "${APO_RUNS:?}" "${APO_FREEZE:?}" "${APO_POLICY:?}" "${APO_POOL:?}" "${APO_CACHE:?}" "${APO_CACHE_BEFORE:?}"
: "${APO_PYTHON:?}" "${APO_REVIEW_PYTHON:?}" "${APO_SCORER:?}" "${APO_SCORER_SHA256:?}"
code=$(cd "$(dirname "$0")/.." && pwd)
export PYTHONPATH="$code/src" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
run="$APO_RUNS/$batch"
release=("$APO_REVIEW_PYTHON" -B "$code/scripts/apo_batch_release.py")
if [[ $mode == consume || $mode == consume-available ]]; then
    shift 2
    exec "${release[@]}" "$mode" "$run" "$@"
fi
[[ $# == 2 ]] || exit 2
"$APO_PYTHON" -B "$code/scripts/apo_batch_release.py" check "$APO_FREEZE" "$batch" "$APO_POLICY"
[[ -x $APO_REVIEW_PYTHON && -f $APO_SCORER && $(sha256sum "$APO_SCORER" | cut -d' ' -f1) == "$APO_SCORER_SHA256" ]]
if [[ $mode == check ]]; then exit 0; fi
mkdir -p -- "$APO_RUNS"
exec "$APO_PYTHON" -B "$code/scripts/apo_batch_mixed.py" "$run" "$APO_FREEZE" "$batch"
