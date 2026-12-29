"""Audit even-y local tables, error bounds, integer sizes and first three coefficients.

Usage: python3 -B audit_inputs.py /path/to/computations/octic [gp]
No search over coefficients a4,...,a8. Only the indicated production inputs are imported.
"""

from fractions import Fraction as Q
from itertools import product
from math import isqrt, comb, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from ast import literal_eval
import os, runpy, sys

if not __debug__:
    raise SystemExit("Use assertions.")
root = Path(sys.argv[1]).resolve()
gp = str(Path(sys.argv[2]).resolve()) if len(sys.argv) > 2 else "gp"
driver = runpy.run_path(str(root / "even" / "run.py"))


def products(parts, m):
    def mul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for j, v in enumerate(a):
            for k, w in enumerate(b):
                out[j + k] += v * w
        return tuple(v % m for v in out)

    polynomials = {(1,)}
    for part in parts:
        polynomials = {mul(x, y) for x, y in product(polynomials, part)}
    return polynomials


def local_tables():
    program = r"""
loc8(n)=Set(vector(8^n,k,Vec(polresultant(y^n-2,x-Pol(digits(k-1,8),y),y))%8));
loc3(n)=my(F=ffinit(3,n,y));Set(vector(3^n,k,Vec(lift(charpoly(Mod(Pol(digits(k-1,3),y),F),x)))));
print(loc8(3));print(loc8(5));
for(n=1,8,print(loc3(n)));
"""
    got = run(
        [gp, "-fq", "-s", "128M"],
        input=program,
        capture_output=True,
        text=True,
        check=True,
    )
    assert not got.stderr, got.stderr
    lines = [literal_eval(x) for x in got.stdout.splitlines()]
    assert len(lines) == 10
    tables = {"m8": products(lines[:2], 8)}
    types = [(1, 3, 4), (8,), (1, 1, 6), (1, 2, 5)]
    tables["m3"] = set().union(
        *(products([lines[d + 1] for d in shape], 3) for shape in types)
    )
    for name, p, types in [
        ("b4", 5, [(1, 1, 2, 4)]),
        ("b6", 5, [(1, 7), (2, 6), (1, 2, 5)]),
        ("c5", 7, [(1, 2, 5), (1, 1, 6)]),
        ("c7", 7, [(1, 7), (8,)]),
    ]:

        def factors(d):
            return [
                tuple(comb(d, i) * (-r) ** i % p for i in range(d + 1))
                for r in range(p)
            ]

        tables[name] = set().union(
            *(products([factors(d) for d in shape], p) for shape in types)
        )
    driver["generate_tables"]()
    for name, rows in tables.items():
        actual = [
            (1, *map(int, x.split()))
            for x in Path(name + ".dat").read_text().splitlines()
        ]
        assert sorted(rows) == actual
    print("All six local tables agree row by row.")
    return {name: {row[1:4] for row in rows} for name, rows in tables.items()}


def bounds(b, c):
    target = 8 * 2**6 * 5**b * 7**c
    z = 0
    for i in reversed(range(20)):
        if (z + 2**i) ** 7 <= 10**28 * target:
            z += 2**i
    S = Q(z + 1, 10000)
    assert (S - Q(1, 10000)) ** 7 <= target < S**7
    B = [1, 0]
    weights = []
    for j in range(2, 8):
        R = S * (8 - j) / (8 * j)
        W = (R + S / 8) ** 8
        bound = W / R ** (8 - j)
        if j == 2:
            bound = min(bound, S**2 / 4)
        if j == 3:
            bound = min(bound, S**3 / 9)
        B.append(1 + isqrt(int(bound)))
        weights.append([int(R ** (8 - i) / W * 10**10) for i in range(9)])
    B.append(1 + int((S / 8) ** 4))
    for t in range(5):
        assert driver["bounds"](6, b, c, t) == ([1, t, *B[2:]], weights)
    assert max(B) + 1 < 10000 and max(map(max, weights)) <= 10**10
    assert max(
        sum(Q(comb(8 - i, j - i), 2 ** (j - i)) for i in range(j + 1)) for j in range(9)
    ) == Q(65, 4)
    assert 16 * 8**8 * 17 * 200000 < 2**63 and 256 * 10**10 < 2**63
    assert 9 * 70 * 200000 + 10000 + 2 * 840 < 2**31
    assert 10**10 * (16 * 10000) ** 2 < 2**127 and 10000 * 8**8 * 2**51 < 2**127
    assert 9 * 2**120 < 2**127 and 10000 * 2**35 < 2**60
    if (b, c) == (6, 7):
        nodes = prod(1 + 2 * B[j] // (1 if j == 7 else 7) for j in range(2, 9))
        assert nodes < 2**63
    else:
        nodes = 448 * prod(1 + 2 * u // 7 for u in B[2:])
        assert 5 * nodes < 2**63
    records = [[6, b, c]]
    for n in range(4, 9):
        r = S * (n - 1) / 56
        assert r > 1
        records.append(
            [
                isqrt(int(Q(2**51 * comb(n, j), comb(8, j)) ** 2 / r**j))
                for j in range(n + 1)
            ]
        )
        bound = [Q(comb(n, j)) for j in range(n + 1)]
        err = [Q(1, 2**35) + Q(10000, 2**51)] * (n + 1)
        for m in (1, 2, 4, 8):
            scale = 2 ** (25 if m == 8 else 35)
            new = [Q(1, scale)] * (n + 1)
            for j, k in product(range(n + 1), repeat=2):
                if (j + k) % 2 == 0:
                    new[(j + k) // 2] += (bound[j] + err[j]) * (
                        bound[k] + err[k]
                    ) - bound[j] * bound[k]
            err = new
            bound = [
                max(comb(k, j) * Q(n, k) ** (m * j) for k in range(1, n + 1))
                for j in range(n + 1)
            ]
            caps = [int(scale * (u + v)) + 1 for u, v in zip(bound, err)]
            assert max(caps) < 2**60
            records.append(caps)
    driver["build"](6, b, c)
    assert records == [
        list(map(int, s.split())) for s in Path("graeffe.dat").read_text().splitlines()
    ]
    print((6, b, c), "S =", f"{z+1}/10000", "caps =", B[2:], "nodes <=", nodes)
    return B, weights


def prefixes(b, c, local):
    B, weights = bounds(b, c)
    sets = [
        (m, local[k]) for m, k in [(8, "m8"), (3, "m3"), (5, f"b{b}"), (7, f"c{c}")]
    ]
    log = (root / "even" / "first-three.log").read_text().splitlines()
    counts = []
    for t in range(5):
        pairs = set()
        for a in range(-B[2], B[2] + 8):
            m = abs(64 * a - 28 * t * t)
            if m >= 64 * B[2]:
                continue
            shift = 112 * t**3 - 384 * t * a
            for d in range(-B[3] - shift // 512 - 1, B[3] - shift // 512 + 2):
                if not t and d < 0:
                    continue
                v = abs(512 * d + shift)
                if v >= 512 * B[3]:
                    continue
                if not all((t % q, a % q, d % q) in allowed for q, allowed in sets):
                    continue
                if any(
                    w[0] * 256 + w[2] * (m // 4) ** 2 + w[3] * (v // 32) ** 2
                    > 256 * 10**10
                    for w in weights
                ):
                    continue
                pairs.add((a, d))
        counts.append(len(pairs))
        if (b, c) == (6, 7):
            with ZipFile(root / "next" / "full.zip") as archive:
                name = f"t{t}/prefixes.txt"
                saved = [
                    tuple(map(int, row.split()))
                    for row in archive.read(name).splitlines()
                ]
                assert sorted(pairs) == sorted(saved)
        else:
            (line,) = [row for row in log if row.startswith(f"6 {b} {c} {t} ")]
            assert int(line.split()[6]) == len(pairs)
    print("prefix counts", counts)


here = Path.cwd()
with TemporaryDirectory() as path:
    try:
        os.chdir(path)
        local = local_tables()
        for b, c in product((4, 6), (5, 7)):
            prefixes(b, c, local)
    finally:
        os.chdir(here)
print(
    "PASS up to and including a3, bounds and tables. No enumeration of a4 through a8."
)
