"""Read a portable data-only bundle and regenerate the signed grid from its bound."""
import hashlib
import json
import math
import zipfile

from .arithmetic import B0, decode_label, primes, require, squarefree_kernel
from .short import smallint, verify_batch

FORMAT = '4511-v2.0'
GRID = tuple(B0)


def universe(bound):
    require(smallint(bound, 1, 5000), 'bound 1..5000')
    return {(s * w, j) for w in range(1, bound + 1, 2) for s in (1, -1) for j in GRID}


def decode(data):
    def obj(pairs):
        out = {}
        for k, v in pairs:
            require(k not in out, f'duplicate JSON key {k}')
            out[k] = v
        return out
    def reject(s):
        raise ValueError(f'invalid JSON number {s}')
    return json.loads(data, object_pairs_hook=obj, parse_constant=reject)


def read_bundle(path):
    with zipfile.ZipFile(path) as z:
        names = {'manifest.json', 'short.json', 'routes.json', 'hints.json'}
        require(set(z.namelist()) == names and len(z.namelist()) == 4, 'wrong archive members')
        require(sum((x.file_size for x in z.infolist())) < 80000000, 'oversized data')
        meta = decode(z.read('manifest.json'))
        require(meta['format'] == FORMAT and meta['exponent'] == 11, 'incompatible format')
        raw = {n: z.read(n) for n in sorted(names - {'manifest.json'})}
        for n, data in raw.items():
            require(meta['sha256'][n] == hashlib.sha256(data).hexdigest(), 'checksum ' + n)
        return (meta, decode(raw['short.json']), decode(raw['routes.json']), decode(raw['hints.json']))


def check_routes(meta, batch, routes, hints, upto=None, use_short=True):
    """Coverage is regenerated independently. No arithmetic result is inferred from route names."""
    b = meta['target']
    wanted = universe(b)
    require(type(meta['prefix']) is int and 0 <= meta['prefix'] <= b, 'invalid prefix')
    known = {'fifth', 'square', 'short', 'quadratic', 'gp', 'prior', 'known', 'open'}
    codes = {}
    missing = []
    for v, j, method in routes:
        require(type(v) == int and type(j) == int and ((v, j) in wanted), 'missing/duplicate/outside grid')
        wanted.remove((v, j))
        require(method in known, 'unknown route')
        if method == 'open':
            missing.append(abs(v))
        if abs(v) in (1, 243, 3125) and j % 5 == 0:
            require(method == 'fifth', 'F')
        elif v > 0 and j % 2 == 0 and math.isqrt(v)**2 == v:
            require(method == 'square', 'S')
        else:
            require(method not in ('fifth', 'square'), 'invalid perfect power')
        codes[v, j] = method
    require(not wanted, 'incomplete grid')
    require(meta['prefix'] == min(missing + [b + 1]) - 1, 'prefix inconsistency')
    expected = {k for k, v in codes.items() if v == 'short'}
    if upto is not None:
        require(smallint(upto, 1, b), 'target outside package or no completed prefix')
        L, K, T = batch
        require(len(T) == len(expected) and {(w, j) for w, j, q in T} == expected, 'wrong short coverage')
        T = [r for r in T if abs(r[0]) <= upto]
        D = {str(squarefree_kernel(w * (1 + j % 2))) for w, j, q in T}
        M = {str(decode_label(w, j)[2]) for w, j, q in T}
        batch = [{k: L[k] for k in D}, {k: K[k] for k in M}, T]
        expected = {k for k in expected if abs(k[0]) <= upto}
    if use_short:
        short = verify_batch(batch, b, progress=True)
        require(short == expected, 'wrong short coverage')
    else:
        # Recompute all numerical cases by the original descent without invoking
        # the character argument, even when a short witness is available.
        short = set()
    primeset = set(primes(2141)) - {2, 5}
    att = {}
    for w, j, q in hints:
        require(type(w) == int and type(j) == int and (w, j) in codes and (w, j) not in att, 'bad hint index')
        require(type(q) == list and len(q) <= 350 and all(type(t) == int and t in primeset and w % t for t in q), 'bad prime hints')
        att[w, j] = q
    return (codes, short, att)
