"""One PARI/GP job per pure quintic field, Python 3.10+.

An accepted transcript records a default bnfcertify and checks the exact
class-number 2-part needed by the supplied sieve.  It is a reproducible run
log, not a portable algebraic proof: re-run certify to check the GP claim.
The GP stack cap does not include executable, heap, or operating-system costs.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import tempfile
import time
from pathlib import Path

PROTOCOL = 451101
_THREAD_ENV = ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
               'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS')


def _check(condition, message):
    if not condition:
        raise ValueError(message)


def _input(m, disc, need, stack_mb):
    for name, n, minimum in [('m', m, 2), ('disc', disc, 1),
                             ('need', need, 0), ('stack_mb', stack_mb, 1)]:
        _check(type(n) is int and n >= minimum, 'invalid ' + name)


def _script(m):
    # A single GP statement sequence.  An error cannot resume at a fresh
    # top-level line and accidentally print a success marker.
    return (
        'default(nbthreads,1);gettime();'
        f'M4511={m};setrand(M4511);'
        'B4511=bnfinit(x^5-M4511,1);'
        'C4511=bnfcertify(B4511);'
        'if(C4511!=1,error("certification"));'
        f'print([{PROTOCOL},M4511,B4511.disc,B4511.no,valuation(B4511.no,2),'
        'Vec(B4511.cyc),C4511,version(),gettime(),default(nbthreads),'
        'default(parisize),default(parisizemax)])\n'
    )


def timed_script(m):
    """Preserve the original mathematical calculation. Report separate CPU timings."""
    return (_script(m).replace('C4511=bnfcertify', 'I4511=gettime();C4511=bnfcertify')
            .replace('print([451101,', 'J4511=gettime();print([451102,')
            .replace('version(),gettime(),', 'version(),I4511+J4511,')
            .replace('default(parisizemax)])', 'default(parisizemax),I4511,J4511])'))


def _parse(stdout, stack_mb):
    rows = json.loads(stdout)
    extra = {}
    if type(rows) is list and len(rows) == 14:
        _check(rows[0] == 451102 and type(rows[0]) is int, 'bad timed tag')
        ti, tc = rows[12:]
        _check(all((type(z) is int and z >= 0 for z in (ti, tc))) and ti + tc == rows[8], 'bad timings')
        extra = dict(init_ms=ti, cert_ms=tc)
        rows = [PROTOCOL] + rows[1:12]
    _check(type(rows) is list and len(rows) == 12, 'malformed GP transcript')
    tag, m, disc, h, v2, cyc, flag, version, ms, threads, size, mx = rows
    _check(all(type(x) is int for x in
               (tag, m, disc, h, v2, flag, ms, threads, size, mx)),
           'non-integer GP data')
    _check(tag == PROTOCOL and flag == 1, 'missing full certification')
    _check(m > 1 and disc > 0 and (h > 0) and (ms >= 0), 'invalid GP field data')
    _check(type(cyc) is list and all(type(x) is int and x > 1 for x in cyc)
           and math.prod(cyc) == h, 'cyclic orders disagree with class number')
    _check(v2 == (h & -h).bit_length() - 1, 'invalid v2(h)')
    _check(type(version) is list and len(version) >= 3 and
           all(type(x) is int and x >= 0 for x in version), 'invalid version')
    _check(threads == 1 and size == stack_mb * (1 << 20) and
           0 <= mx <= size, 'unexpected GP threads or stack settings')
    return dict(actual_m=m, actual_disc=disc, h=h, v2=v2, cyc=cyc, certified=flag,
                version='.'.join(map(str, version)), cpu_s=ms / 1000.0,
                threads=threads, stack_bytes=size, stack_max_bytes=mx, **extra)


def _same(a, b):
    # Unlike ordinary equality, do not treat True as 1 or 1.0 as 1.
    return type(a) is type(b) and a == b and (
        type(b) is not list or all(type(x) is int for x in a))


def validate(record, m: int, disc: int, need: int) -> bool:
    """Reparse a saved transcript and compare it with the current task."""
    try:
        if not isinstance(record, dict):
            return False
        cap = record['stack_mb']
        _input(m, disc, need, cap)
        if not (type(record['stdout']) is str and
                type(record['stderr']) is str and not record['stderr'].strip()):
            return False
        parsed = _parse(record['stdout'], cap)
        if (parsed['actual_m'], parsed['actual_disc'], parsed['v2']) != (m, disc, need):
            return False
        timed = 'init_ms' in parsed
        expected = dict(protocol=451102 if timed else PROTOCOL, ok=True, status='ok', returncode=0,
                        m=m, disc=disc, need=need, error='', script=timed_script(m) if timed else _script(m), **parsed)
        return all((_same(record[k], v) for k, v in expected.items()))
    except (KeyError, TypeError, ValueError, OverflowError, RecursionError):
        return False


def certify(m: int, disc: int, need: int, *, gp='gp', stack_mb=192,
            timeout=600.0, stop=None, timed=False, on_start=None) -> dict:
    """Run a fresh process; timeout in seconds (0/None = unlimited).

    stop may be a threading.Event shared between workers. Only status 'ok'
    is usable. A mismatch must be investigated instead of hiding it by retry.
    Pass an executable name or path, never a shell command or argument string.
    """
    started = time.monotonic()
    rec = dict(protocol=PROTOCOL, ok=False, status='error', m=m, disc=disc,
               need=need, stack_mb=stack_mb, timeout=timeout, returncode=None,
               h=None, v2=None, cyc=None, version=None, cpu_s=None, wall_s=None,
               actual_m=None, actual_disc=None, certified=None, script=None,
               error='', stderr='', stdout='')
    try:
        _input(m, disc, need, stack_mb)
        if timeout is not None:
            _check(math.isfinite(timeout) and timeout >= 0, 'invalid timeout')
        if stop is not None and stop.is_set():
            rec.update(status='cancelled', error='stopped before launch')
            return rec
        exe = os.fsdecode(os.fspath(gp))
        _check(exe != '' and Path(exe).suffix.lower() not in ('.bat', '.cmd'),
               'provide gp or a path to the GP executable')
        cmd = [exe, '-fq', '-s', str(stack_mb * (1 << 20))]
        env = dict(os.environ)
        env.update({name: '1' for name in _THREAD_ENV})
        rec.update(argv=cmd, script=timed_script(m) if timed else _script(m), protocol=451102 if timed else PROTOCOL)
        # Files rather than pipes avoid buffer deadlocks and extra reader
        # threads on Windows. No shell, no user gprc, no inherited GP state.
        with (tempfile.TemporaryFile() as inp, tempfile.TemporaryFile() as out,
              tempfile.TemporaryFile() as err):
            inp.write(rec['script'].encode('ascii'))
            inp.seek(0)
            p = subprocess.Popen(cmd, stdin=inp, stdout=out, stderr=err,
                                 env=env, shell=False)
            try:
                if on_start is not None:
                    on_start(m, p)
                while True:
                    if stop is not None and stop.is_set():
                        rec.update(status='cancelled', error='stop requested')
                        break
                    delay = 0.15
                    if timeout:
                        remaining = timeout - (time.monotonic() - started)
                        if remaining <= 0:
                            rec.update(status='timeout', error='field timeout')
                            break
                        delay = min(delay, remaining)
                    try:
                        p.wait(timeout=delay)
                        if stop is not None and stop.is_set():
                            rec.update(status='cancelled', error='stop requested')
                        elif timeout and time.monotonic() - started >= timeout:
                            rec.update(status='timeout', error='field timeout')
                        break
                    except subprocess.TimeoutExpired:
                        pass
            finally:
                if p.poll() is None:
                    p.kill()
                rec['returncode'] = p.wait()
                for name, stream in (('stdout', out), ('stderr', err)):
                    stream.seek(0)
                    rec[name] = stream.read().decode('utf-8', errors='replace')
        if rec['status'] in ('cancelled', 'timeout'):
            return rec
        _check(rec['returncode'] == 0, f"GP exit {rec['returncode']}")
        _check(not rec['stderr'].strip(), 'GP wrote to stderr')
        parsed = _parse(rec['stdout'], stack_mb)
        _check(('init_ms' in parsed) == timed, 'wrong timing protocol')
        rec.update(parsed)
        actual = (parsed['actual_m'], parsed['actual_disc'], parsed['v2'])
        if actual != (m, disc, need):
            rec.update(status='mismatch', error=f'unexpected (m, disc, v2) = {actual}')
            return rec
        rec.update(ok=True, status='ok')
    except Exception as exc:
        rec.update(ok=False, status='error', error=f'{type(exc).__name__}: {exc}')
    finally:
        rec['wall_s'] = round(time.monotonic() - started, 6)
    return rec
