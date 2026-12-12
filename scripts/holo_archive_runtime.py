"""Archive request limits and crash-safe publication for the rolling M3 runner."""
from collections import deque
from contextlib import contextmanager, ExitStack
import json
import os
from pathlib import Path
import subprocess
import tempfile
from threading import Condition
import time
from urllib.parse import urlsplit


def sync_path(path):
    flags = os.O_RDONLY | (getattr(os, 'O_DIRECTORY', 0) if path.is_dir() else 0)
    fd = os.open(path, flags)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def durable_json(path, value, *, compact=False):
    """Publish fully written JSON; on Linux persist the directory rename too."""
    with tempfile.NamedTemporaryFile(mode='w', encoding='utf8', newline='\n',
                                     prefix=f'.{path.name}.', dir=path.parent, delete=False) as f:
        temp = Path(f.name)
        try:
            if compact:
                json.dump(value, f, ensure_ascii=False, separators=(',', ':'), sort_keys=True)
            else:
                json.dump(value, f, ensure_ascii=False, indent=2, sort_keys=True)
            f.write('\n'); f.flush(); os.fsync(f.fileno())
        except BaseException:
            f.close(); temp.unlink(missing_ok=True)
            raise
    try:
        temp.replace(path)
        if os.name == 'posix':
            sync_path(path.parent)
    finally:
        temp.unlink(missing_ok=True)


class ArchiveAdmissionTimeout(TimeoutError):
    """The request could not start before its local slot deadline."""


class Archive:
    """One process-wide slot budget with protected main, HEAD, and retry lanes."""
    def __init__(self, folder, limit, ancillary, *, local_test=False, lease_fds=()):
        if not 1 <= ancillary < limit:
            raise ValueError('archive slots must leave a main GET reserve')
        self.folder = Path(folder); self.folder.mkdir(parents=True, exist_ok=True)
        self.limit = limit; self.ancillary = ancillary; self.local_test = local_test
        self.lease_fds = tuple(lease_fds)
        self._head_condition = Condition()
        self._head_waiters = deque()

    @contextmanager
    def slot(self, kind, deadline=None, *, trace=None):
        import fcntl
        if kind not in {'get', 'head', 'retry', 'range'}:
            raise ValueError('unknown archive request category')
        enqueued=time.monotonic()
        reserved=min(2,self.ancillary)
        if kind=='get':
            slots=range(self.limit-1,reserved-1,-1)
        else:
            # Each auxiliary class keeps a slot even if the other class and GET
            # saturate the shared slots. Range uses the retry lane and shared slots.
            own=0 if kind=='head' or reserved==1 else 1
            slots=(*range(reserved,self.ancillary),own)
        while deadline is None or time.monotonic() < deadline:
            for number in slots:
                with (self.folder/f'{number:03d}.lock').open('ab') as f:
                    try:
                        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    except BlockingIOError:
                        continue
                    try:
                        yield number, f.fileno()
                    finally:
                        fcntl.flock(f, fcntl.LOCK_UN)
                    return
            remaining=.012 if deadline is None else min(.012,max(0,deadline-time.monotonic()))
            if remaining: time.sleep(remaining)
        self._admission_timeout(kind, enqueued, trace)

    @staticmethod
    def _admission_timeout(kind, queued, trace):
        if trace is not None:
            trace.update(kind=kind, queued_s=round(time.monotonic()-queued, 4), phase='QUEUE',
                         http_started=False, exit_code=28, body_bytes=0)
        raise ArchiveAdmissionTimeout('Archive slot wait exhausted local admission budget')

    @contextmanager
    def _head_slot(self, queued, deadline, trace):
        # The bounded lookahead and retry pools share this FIFO. Advance once a
        # slot is acquired, so spare shared slots remain available in parallel.
        token = object()
        condition = self._head_condition
        with condition:
            self._head_waiters.append(token)
        with ExitStack() as held:
            try:
                with condition:
                    while self._head_waiters[0] is not token:
                        left = deadline - time.monotonic()
                        if left <= 0:
                            self._admission_timeout('head', queued, trace)
                        condition.wait(left)
                try:
                    slot = held.enter_context(self.slot('head', deadline, trace=trace))
                except ArchiveAdmissionTimeout:
                    self._admission_timeout('head', queued, trace)
            finally:
                with condition:
                    self._head_waiters.remove(token)
                    condition.notify_all()
            yield slot

    def request(self, url, kind, output, seconds, trace, *, headers=(), deadline=None, queue_deadline=None,
                max_bytes=None, lease_fds=()):
        if queue_deadline is not None and (kind not in {'head', 'get'} or deadline is not None):
            raise ValueError('Separate bounded admission requires HEAD or GET without a combined deadline')
        parsed = urlsplit(url)
        protocol = '=https'
        if self.local_test and parsed.scheme == 'http' and parsed.hostname == '127.0.0.1':
            protocol = '=http'
        elif (parsed.scheme != 'https' or parsed.netloc != 'files-versioned.rcsb.org'
              or not parsed.path.startswith('/pdb_versioned/data/entries/') or parsed.query or parsed.fragment):
            raise ValueError('archive request outside the fixed RCSB archive')
        output = Path(output)
        queued = time.monotonic()
        admission = (self._head_slot(queued, queue_deadline, trace)
                     if kind == 'head' and queue_deadline is not None
                     else self.slot(kind, queue_deadline if queue_deadline is not None else deadline, trace=trace))
        with admission as (number, slot_fd):
            started = time.monotonic()
            remaining = min(seconds, deadline-started) if deadline is not None else seconds
            if remaining < .005:
                self._admission_timeout(kind, queued, trace)
            trace.update(kind=kind, slot=number, queued_s=round(started-queued, 4), started_monotonic=started,
                         phase='HTTP', http_started=True)
            fmt = '%{http_code}\t%{size_download}\t%{time_starttransfer}\t%{time_total}'
            with tempfile.TemporaryFile() as header:
                cmd = ['curl', '-q', '--silent', '--show-error', '--globoff', '--proto', protocol,
                       '--retry', '0', '--max-time', f'{remaining:.3f}',
                       '--connect-timeout', f'{min(10, remaining):.3f}', '--output', str(output),
                       '--dump-header', '/dev/fd/'+str(header.fileno()), '--write-out', fmt,
                       '--header', 'Accept-Encoding: identity', '--user-agent', 'APHCP-fixed-archive/2']
                if max_bytes is not None:
                    if max_bytes <= 0:
                        raise ValueError('Archive byte limit must be positive')
                    cmd += ['--max-filesize', str(max_bytes)]
                if kind == 'head':
                    cmd += ['--head']
                for h in headers:
                    cmd += ['--header', h]
                try:
                    result = subprocess.run(cmd+['--url',url], capture_output=True,
                                            pass_fds=(header.fileno(), slot_fd, *self.lease_fds, *lease_fds),
                                            timeout=remaining+.20)
                except subprocess.TimeoutExpired as exc:
                    trace.update(exit_code=28, body_bytes=output.stat().st_size if output.is_file() and kind!='head' else 0)
                    raise TimeoutError('Archive transport watchdog expired') from exc
                finally:
                    trace.update(finished_monotonic=time.monotonic(), elapsed_s=round(time.monotonic()-started,4))
                trace['exit_code'] = result.returncode
                fields = result.stdout.decode('ascii', errors='replace').strip().split('\t')
                if len(fields) == 4:
                    code,size,ttfb,wall = fields
                    trace.update(http_status=int(code), body_bytes=int(float(size)), ttfb_s=float(ttfb), transfer_s=float(wall))
                if result.returncode == 28:
                    raise TimeoutError('Archive transfer exhausted its wall-clock budget')
                if result.returncode:
                    raise OSError(f'Archive transfer failed (curl {result.returncode})')
                header.seek(0)
                raw = header.read().decode('iso-8859-1').replace('\r\n','\n').strip()
                lines = raw.split('\n\n')[-1].splitlines()[1:]
                return {k.lower():v.strip() for line in lines if ':' in line for k,v in [line.split(':',1)]}

    def head(self, pin, seconds=12, *, queue_seconds=150):
        from datetime import datetime, timezone
        if seconds <= 0 or queue_seconds <= 0:
            raise ValueError('HEAD requires positive HTTP and admission budgets')
        trace = {}; out = pin | {'checked_utc':datetime.now(timezone.utc).isoformat()}
        try:
            fields = self.request(pin['source_url'], 'head', '/dev/null', seconds, trace,
                                  queue_deadline=time.monotonic()+queue_seconds)
            n = int(fields.get('content-length', 0)); status = trace.get('http_status')
            if status==200 and n>0:
                return out | {'status':status,'content_length':n,'final_url':pin['source_url'],
                              'availability':'VERIFIED','request':trace}
        except (OSError, ValueError) as e:
            out['error']=f'{type(e).__name__}: {e}'
        domain = 'LOCAL_ADMISSION' if trace.get('phase') == 'QUEUE' else 'ARCHIVE_RESPONSE'
        return out | {'status':trace.get('http_status'),'availability':'DEFERRED_BEFORE_FREEZE',
                      'failure_domain':domain,'request':trace}
