"""An isolated GP subprocess receives only validated labels, certified orders, and prime hints."""
from collections import Counter
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from .arithmetic import decode_label, require, primes
from .bundle import GRID, decode

ALLOWED = frozenset(primes(2141)) - {2}
GP_SOURCE = Path(__file__).with_name('descent.gp').read_text(encoding='ascii')


def gp_path(value):
    path = shutil.which(value)
    if not path and os.name == "nt" and value == "gp":
        for name in ('ProgramFiles(x86)', 'ProgramFiles', 'LOCALAPPDATA'):
            if not os.environ.get(name):
                continue
            for pat in ('Pari*/gp.exe', 'Pari*/bin/gp.exe', 'Programs/Pari*/gp.exe'):
                hit = next(Path(os.environ[name]).glob(pat), None)
                if hit:
                    path = str(hit)
                    break
            if path:
                break
    require(path and Path(path).suffix.lower() not in ('.bat', '.cmd'), 'GP unavailable. Provide --gp path/to/gp')
    return str(Path(path).resolve())


def command(w, skip, hints, orders):
    z = sorted([list(t) for t in skip if abs(t[0]) == w])
    # Inputs were checked as integers before interpolation. No GP string is taken from the package.
    insert = ''.join('mapput(hints,' + json.dumps([v, j]) + ',' + json.dumps(hints[v, j]) + ');'
                   for v in (w, -w) for j in GRID if hints.get((v, j)))
    for m,info in sorted(orders.items()):
        require(type(m) is int and len(info)==3 and all(type(x) is int for x in info), 'bad order input')
        insert+=f'mapput(orders,{m},{json.dumps(info)});'
    line = f'iferr(run({w},[11],Set({json.dumps(z)})),E,print("ERROR ",E);quit(1));quit(0)'
    return (GP_SOURCE + '\n' + insert + line + '\n').encode('ascii')


def check_out(w, skip, out, orders):
    left = {(v, j) for v in (w, -w) for j in GRID} - skip
    count = Counter()
    reuse, reps, used = set(), set(), set()
    lines = out.splitlines()
    require(lines and lines[-1] == 'OK ' + str(w), f'no GP end marker at w={w}: {out[-360:]}')
    for row in lines[:-1]:
        if row.startswith('REUSE '):
            m,rep,d,h=decode(row[6:])
            require(m in orders and tuple(orders[m])==(rep,d,h) and m not in reuse,'wrong certificate')
            reuse.add(m)
            continue
        if row.startswith('K '):
            m,d,cyc,e,bound,n,t=decode(row[2:])
            require(m in reuse and m not in reps and d==orders[m][1] and math.prod(cyc)==orders[m][2]
                    and 2**e==(math.prod(cyc)&-math.prod(cyc)) and 3<=bound<=2003 and 0<=t<=n, 'K output')
            reps.add(m)
        if row.startswith('L '):
            d,ev,cyc,num=decode(row[2:])
            require(ev in (0,1) and 0<=num and all(type(u) is int and u>1 for u in cyc),'L output')
        if row.startswith(('K ', 'L ', 'FIVE ', 'AUX ')):
            count[row.split()[0]] += 1
            continue
        require(row.startswith(('Q ', 'R ', 'S ', 'F ')), f'GP reported {row[:140]}')
        a = decode(row[2:])
        v, b, j = a[:3]
        require(b == 11 and (v, j) in left, 'GP coverage')
        left.remove((v, j))
        fifth = w in (1,243,3125) and j%5==0
        square = v>0 and math.isqrt(w)**2==w and j%2==0 and not fifth
        require((row[0]=='F')==fifth and (row[0]=='S')==square,'perfect power mismatch')
        count[row[0]] += 1
        if row[0] == 'R':
            m, n, t, qs = a[3:]
            used.add(m)
            require(m in reps and m == decode_label(v, j)[2] and n > 0 and t >= 0 and len(qs) == n*t and
                    all(type(q) is int and q in ALLOWED and w % q for q in qs), 'GP local contradiction missing')
        else:
            require(len(a) == 3, 'malformed row')
    require(reuse==reps==used,'wrong quintic field coverage')
    require(not left, f'unprocessed GP labels {left}')
    return count


def execute(gp, w, skip, hints, orders, stop):
    code = command(w, skip, hints, orders)
    for size in (64, 128, 256, 512):
        if stop.is_set():
            raise RuntimeError('interrupted')
        with tempfile.TemporaryFile() as src, tempfile.TemporaryFile() as dst, tempfile.TemporaryFile() as err:
            src.write(code)
            src.seek(0)
            with subprocess.Popen([gp, '-fq', '-s', str(size << 20)], stdin=src, stdout=dst, stderr=err,
                        env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')) as proc:
                while proc.poll() is None:
                    if stop.wait(.05):
                        proc.kill()
                        proc.wait()
                        raise RuntimeError('interrupted')
                dst.seek(0)
                err.seek(0)
                out = dst.read().decode('utf8', 'replace')
                msg = err.read().decode('utf8', 'replace')
            if 'pari stack overflow' in (out + msg).lower() and size < 512:
                continue
            require(proc.returncode == 0 and (not msg.strip()), f'GP failed at {w}: {msg[-420:]} {out[-230:]}')
            return (check_out(w, skip, out, orders), out)
