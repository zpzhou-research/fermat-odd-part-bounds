"""Small-prime checks and final fibres for (3,4,p). Python 3.10+, no packages."""
from collections import defaultdict
from math import gcd, isqrt
from pathlib import Path
from zipfile import ZipFile
import json

if not __debug__:
    raise SystemExit("Run without -O.")

curves = {"54a1": (189, 702), "96a1": (-189, 540), "27a1": (0, -432),
          "288a1": (3, 0), "864b1": (-24, 48)}


def local(q):
    assert q >= 5 and all(q % i for i in range(2, isqrt(q)+1))
    chi = [-1]*q
    chi[0] = 0
    for x in range(1, q):
        chi[x*x % q] = 1

    def trace(a, b):
        return -sum(chi[(x**3 + a*x + b) % q] for x in range(q))

    return chi, trace


for q, E, d, expected in [(7, "54a1", 1, (-1, 8, [])),
                           (17, "96a1", 6, (-6, 18, [(13, 7)]))]:
    chi, trace = local(q)
    a = trace(*curves[E])
    mult = chi[(-3*d) % q]*(q+1)
    assert abs(a-mult) in (9, 24)
    ts = sorted({chi[d]*trace(3*u, -2*v*v)
                 for u in range(q) for v in range(q) if (u**3+v**4) % q})
    assert a not in ts and all(abs(t-a) < 17 for t in ts)
    hits = [(p, t) for p in (11, 13) for t in ts if (t-a) % p == 0]
    assert (a, mult, hits) == expected
    print("q", q, "curve", E, "a", a, "bad", mult, "good", ts, "matches", hits)

archive = Path(__file__).resolve().parents[1] / "sections-2-6" / "proof-34.zip"
with ZipFile(archive) as z:
    data = json.loads(z.read("proof-34/log/full34.json"))
retained = sorted(map(tuple, data["retained"]))
assert len(retained) == len(set(retained)) == 13
old = {tuple(row["triple"]): row for row in data["last"]}
assert set(retained) == set(old)
for p, E, d, z in retained:
    q = {"27a1": 823, "288a1": 709, "864b1": 457}[E]
    assert p == 11 and gcd(q, p*z) == 1
    chi, trace = local(q)
    a = trace(*curves[E])
    roots = defaultdict(list)
    for u in range(q):
        roots[pow(u, 3, q)].append(u)
    target = pow(z, p, q)
    ts = set()
    size = 0
    for v in range(q):
        for u in roots[(target - v**4) % q]:
            size += 1
            t = chi[d % q]*trace(3*u, -2*v*v)
            assert t*t <= 4*q
            if (t-a) % p == 0:
                ts.add(t)
    prev = old[p, E, d, z]
    assert (q, a, size, sorted(ts)) == (prev["q"], prev["a"], prev["n"], prev["traces"])
    if q == 457:
        assert not ts
    else:
        order = 3 if q == 823 else 4
        assert q % order == 1 and a % p and 16*q < p**4
        assert all((x*x+(x if order == 3 else 0)+1) % p for x in range(p))
        assert a*a-4*q == (-27 if order == 3 else -16)*p*p
        assert a not in ts and all((t*t-4*q) % (p*p) for t in ts)
    print(z, E, d, "q", q, "a", a, "pairs", size, "traces", sorted(ts))
print("PASS")
