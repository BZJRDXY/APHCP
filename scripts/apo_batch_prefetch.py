"""Populate independent score receipts while ordinary structure screening runs."""
from pathlib import Path
import sys
from apo_batch_release import prefetch_review

if __name__ == "__main__":
    run, scorer, expected_sha, workers = sys.argv[1:]
    prefetch_review(Path(run), Path(scorer), expected_sha, int(workers))
