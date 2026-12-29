"""Regenerate the reducible case and the last local test for (3,5,p).

Python 3.10+, standard library only. No mathematical input files are needed.
The optional final comparison reads the existing archive as data.
"""
import argparse
from collections import Counter
import json
from math import gcd, isqrt, prod
from pathlib import Path
from zipfile import ZipFile

if not __debug__:
    raise SystemExit("Run without -O so all checks are active.")


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


def large_prime_factors(n):
    """Yield each prime divisor >= 11 once."""
    assert n > 0
    i = 2
    while i*i <= n:
        if n % i == 0:
            if i >= 11:
                yield i
            while n % i == 0:
                n //= i
        i += 1
    if n >= 11:
        yield n


def orbit_reps(q):
    # For xy nonzero, y^5/x^3 is a complete invariant. The omitted
    # value -1 gives singular reduction. Include both coordinate axes.
    for s in range(1, q-1):
        yield pow(s, 3, q), pow(s, 2, q)
    for m in (5, 3):
        classes = {}
        for t in range(1, q):
            classes.setdefault(pow(t, (q-1)//gcd(q-1, m), q), t)
        assert len(classes) == gcd(q-1, m)
        for t in classes.values():
            yield (t, 0) if m == 5 else (0, t)


def counts(q, target=None):
    """Yield h,H1,H2 for one split prime. Optionally restrict h before counting."""
    assert prime(q) and q > 5 and q % 5 in (1, 4)
    chi = [-1]*q
    chi[0] = 0
    for i in range(1, q):
        chi[i*i % q] = 1
    d = chi.index(-1)
    # U = a + b sqrt(d). Conjugation pairs b and -b.
    # Store the coordinates of U, U^3, U^6 once for all sextics.
    points = []
    for a in range(q):
        for b in range((q+1)//2):
            c = a*(a*a + 3*d*b*b) % q
            e = b*(3*a*a + d*b*b) % q
            points.append((a, b, c, e, (c*c+d*e*e) % q, 2*c*e % q))
    reps = list(orbit_reps(q))
    assert len(reps) == q-2 + gcd(5, q-1) + gcd(3, q-1)
    for x, y in reps:
        h = pow(x**3+y**5, (q-1)//gcd(q-1, 15), q)
        assert h != 0
        if target is not None and h != target:
            continue
        h1 = h2 = -1   # Two points at infinity.
        k, l, m = 10*y, 12*x, 5*y*y
        for a, b, c, e, g, j in points:
            u = (g + k*c + l*a + m) % q
            if b:
                v = (j + k*e + l*b) % q
                # The quadratic character over F_(q^2) is chi of the norm.
                h2 -= 2 * chi[(u*u - d*v*v) % q]
            else:
                h1 -= chi[u]
                h2 -= int(u != 0)
        assert h1*h1 <= 16*q and abs(h2) <= 4*q
        yield h, h1, h2


def ray():
    tables, exceptions = {}, {}
    for q in range(11, 150):
        if not (prime(q) and q % 5 in (1, 4)):
            continue
        eps = 1 if q % 15 in (1, 14) else -1
        tables[q] = list(counts(q))
        exceptions[q] = {q}
        for _, t1, t2 in tables[q]:
            g = gcd(t1 - 2*eps*(q+1), t2 - 2*(q*q+1))
            exceptions[q].update(large_prime_factors(g))
        print("q", q, "orbits", len(tables[q]), "E_q", sorted(exceptions[q]))
    union = set().union(*exceptions.values())
    assert (len(tables), sum(map(len, tables.values())), len(union)) == (15, 1159, 27)
    print("Union of exceptional sets", sorted(union))
    products = {}
    for p in sorted(union):
        factors = [q for q in tables if p not in exceptions[q]]
        assert len(factors) >= 9 or p == 17
        products[p] = prod(factors)
        print("p", p, "D(p)", products[p], "factors", factors)
    # Every other p has the entire product.
    print("Other primes", prod(tables))
    assert min(products.values()) == products[17] == 13382504721421
    assert prod(sorted(tables)[:9]) > products[17] > 2*10**12
    return tables, exceptions


def last_test():
    n, p, q = 304513198781, 11, 751
    target = pow(n, p*((q-1)//gcd(q-1, 15)), q)
    assert (n % q, target) == (319, 76)
    assert {( (a+b) % p, (a*a+b*b-4*q) % p )
            for a, b in [(10, 9), (9, 10)]} == {(8, 4)}
    rows = list(counts(q, target))
    matched = [(a, b) for _, a, b in rows if (a % p, b % p) == (8, 4)]
    print("q", q, "h", target, "orbits", len(rows), "matches", matched)
    assert len(rows) == 44 and not matched
    return rows


def compare_archive(tables, exceptions, last):
    path = Path(__file__).resolve().parents[1] / "sections-2-6" / "proof-35.zip"
    with ZipFile(path) as src:
        recorded = json.loads(src.read("evidence/ray.json"))["exceptions"]
        trace_data = src.read("evidence/points.txt").decode().splitlines()
        lines = json.loads(src.read("evidence/p11_N33.json"))["lines"]
    for q, eq in exceptions.items():
        assert sorted(eq) == recorded[str(q)]
    old = Counter()
    for row in trace_data:
        q, _, h, a, b = row.split()
        if int(q) in tables or (int(q), int(h)) == (751, 76):
            old[int(q), int(h), int(a), int(b)] += 1
    new = Counter((q, *row) for q, data in tables.items() for row in data)
    new.update((751, *row) for row in last)
    assert new == old
    ratios = [tuple(line["local"][-1][:3]) for line in lines
              if 304513198781 in line["through691"]]
    assert sorted(ratios) == [(751, 9, 10), (751, 10, 9)]
    print("Archive check passed for the 15 sets, 1203 orbit records and both final ratios.")


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--compare", action="store_true")
    options = args.parse_args()
    tables, exceptions = ray()
    last = last_test()
    if options.compare:
        compare_archive(tables, exceptions, last)
    print("PASS")
