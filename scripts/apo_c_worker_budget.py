"""Shared execution leases for CPU-intensive Apo work across window processes."""
from contextlib import contextmanager
from pathlib import Path
import os
import time
from threading import local

_METADATA_THREAD = local()

def _binding(directory_key, count_key, limit):
    directory = os.environ.get(directory_key)
    raw = os.environ.get(count_key)
    if directory is None and raw is None:
        return None
    if not directory or not raw or not 1 <= int(raw) <= limit:
        raise ValueError(f"invalid shared budget {directory_key}/{count_key}")
    path = Path(directory)
    if not path.is_absolute() or not path.is_dir() or path.resolve() != path:
        raise ValueError(f"{directory_key} must be an existing absolute path")
    return {"directory": str(path), "slots": int(raw)}

def binding():
    return _binding("APO_CPU_BUDGET_ROOT", "APO_CPU_TASK_LIMIT", 64)


def metadata_binding():
    return _binding("APO_METADATA_BUDGET_ROOT", "APO_METADATA_REQUEST_LIMIT", 16)


@contextmanager
def _lease(config, name):
    if config is None:
        yield
        return
    if os.name != "posix":
        raise RuntimeError("shared Apo execution leases require a POSIX host")
    import fcntl

    root = Path(config["directory"])
    slots = config["slots"]
    first = os.getpid() % slots
    while True:
        for i in range(slots):
            slot = root / ("%s-%02d.lock" % (name, (first + i) % slots))
            fd = os.open(slot, os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
            try:
                try:
                    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    continue
                yield
                return
            finally:
                os.close(fd)
        time.sleep(0.02)


@contextmanager
def cpu_lease():
    with _lease(binding(), "cpu"):
        yield


@contextmanager
def metadata_lease():
    # requests follows redirects through a nested Session.send in the same
    # thread; that request chain must hold a single slot.
    if getattr(_METADATA_THREAD, "active", False):
        yield
        return
    with _lease(metadata_binding(), "http"):
        _METADATA_THREAD.active = True
        try:
            yield
        finally:
            _METADATA_THREAD.active = False
