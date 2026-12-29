"""Replay the quadratic-field sieves in the bounds45 archive.

Use Python 3.10+ without -O. Invoke with the path to the ZIP.
Pure integer arithmetic. No call to GP or the original verifier.
Compare counts per row, not the choice of generators. In degree five
only discriminants are checked. Use a separate transcript verifier for
the GP requests and further steps of the paired sieve.
"""
from collections import Counter
from functools import cache
from math import isqrt
from zipfile import ZipFile
import json
import sys

if not __debug__:
    raise RuntimeError('Do not use optimization. The checks use assert statements.')


@cache
def classno(D):
    if D < 0:
        # Primitive reduced forms (fundamental D). For ambiguous boundary use b >= 0.
        h = 0
        for a in range(1, 1 + isqrt(-D // 3)):
            for b in range(-a + 1, a + 1):
                c, r = divmod(b * b - D, 4 * a)
                if r == 0 and (c > a or (c == a and b >= 0)):
                    h += 1
        return h
    # Real case: counts cycles of reduced complete quotients (sqrt(D)+b)/(2a)>1
    # with conjugate between -1 and 0. The Gauss map permutes these, and
    # tail-equivalence identifies ordinary (not narrow) ideal classes.
    m = isqrt(D)
    reduced = set()
    for b in range(1, m + 1):
        for a in range((m - b) // 2 + 1, (m + b) // 2 + 1):
            if (D - b * b) % (4 * a) == 0:
                reduced.add((a, b))
    h = 0
    while reduced:
        h += 1
        start = a, b = next(iter(reduced))
        while True:
            reduced.remove((a, b))
            b = 2 * a * ((m + b) // (2 * a)) - b
            a, r = divmod(D - b * b, 4 * a)
            assert r == 0
            if (a, b) == start:
                break
    return h


def kdisc(m):
    r = m
    # Away from 5 the different contributes q^4 for totally ramified q.
    # At 5, a valuation prime to five gives, up to a fifth power and a
    # change of generator, a radicand of valuation 1, hence exponent 9.
    # For unit m, use the translated Eisenstein polynomial (exponent 5),
    # or Q_5 times the cyclotomic field (exponent 3) if m^4=1 mod 25.
    ans = 1
    for q in range(2, m + 1):
        if r == 1:
            break
        if r % q:
            continue
        e = 0
        while r % q == 0:
            r //= q
            e += 1
        if e % 5 and q != 5:
            ans *= q ** 4
    if m % 5 == 0:
        assert m % 3125
        ans *= 5 ** 9
    else:
        ans *= 5 ** (3 if m ** 4 % 25 == 1 else 5)
    return ans


def prime(n):
    return n > 1 and all((n % p for p in range(2, isqrt(n) + 1)))

Q = [i for i in range(1001, 8000) if prime(i)]
AUX = [i for i in range(3, 500) if prime(i) and i % 5 in (1, 4)]


def mul(u, v, d, m=None):
    a, b = u
    c, e = v
    x = a * c + d * b * e
    y = b * c + a * e
    return (x % m, y % m) if m else (x, y)


def power(u, n, d, m=None):
    x = (1, 0)
    while n:
        if n & 1:
            x = mul(x, u, d, m)
        u = mul(u, u, d, m)
        n >>= 1
    return x


@cache
def pell(d):
    # First Pell unit of norm +/-1 from the continued fraction of sqrt(d).
    # Z[sqrt(d)]^* has index dividing 3 in O^* when the conductor is 2:
    # the units of O/2O have order 1 or 3. Hence this suffices modulo fifth powers.
    a = isqrt(d)
    c, v, u, t = (1, 0, 0, 1)
    m = 0
    D = 1
    r = a
    while True:
        c, u = (u + r * c, c)
        v, t = (t + r * v, v)
        if abs(c * c - v * v * d) == 1:
            return (c, v)
        m = D * r - m
        D = (d - m * m) // D
        r = (a + m) // D


def norm(x, d):
    return x[0] * x[0] - d * x[1] * x[1]


def gen(d, q, e):
    # Produce 2^5 times a generator of P^e, with P over q. The integral
    # basis is 1,(s+sqrt(d))/t. Lift a simple root modulo q^e and look
    # for a generator by lattice reduction or continued fractions.
    # Only successes are used, and checked by norm and primitivity.
    t = 2 if d % 4 == 1 else 1
    s = t - 1
    if d % q == 0:
        return None
    V = (d - s * s) // (t * t)
    r = next((x for x in range(q) if (x * x - s * x - V) % q == 0), None)
    if r is None:
        return None
    inv = pow(2 * r - s, -1, q)
    M = q
    for i in range(e - 1):
        r += M * (-(r * r - s * r - V) // M * inv % q)
        M *= q
    assert (r * r - s * r - V) % M == 0
    # Basis (M, t*r-s+sqrt(d) over t) for the conjugate ideal.
    if d < 0:
        u, v = ((t * M, 0), (t * r - s, 1))
        while True:
            if norm(u, d) > norm(v, d):
                u, v = (v, u)
            c = norm(u, d)
            if c == M * t * t:
                break
            dot = u[0] * v[0] - d * u[1] * v[1]
            if abs(2 * dot) <= c:
                return None
            k = (2 * dot + c) // (2 * c)
            v = (v[0] - k * u[0], v[1] - k * u[1])
    else:
        a, b = (t * r - s, t * M)
        p0, p1, r0, r1 = (0, 1, 1, 0)
        for i in range(350):
            k = (a + isqrt(d) + (b < 0)) // b
            p0, p1 = (p1, k * p1 + p0)
            r0, r1 = (r1, k * r1 + r0)
            u = (t * M * p1 - r1 * (t * r - s), -r1)
            if abs(norm(u, d)) == M * t * t:
                break
            a = k * b - a
            b = (d - a * a) // b
        else:
            return None
    assert (u[0] - s * u[1]) % t == 0
    assert abs(norm(u, d)) == M * t * t
    assert u[1] % q
    assert (u[0] - u[1] * (t * r - s)) % M == 0
    return (u[0] * (32 // t), u[1] * (32 // t))


def unrepresented(d, q, e):
    # Rule out a generator (a+b sqrt(d))/t of P^e. The conjugate
    # valuations differ, so q does not divide b. In a real field, multiply
    # by a power of the Pell unit so that both conjugates have absolute
    # value <= sqrt(M*U). Taking their difference bounds b.
    M = q ** e
    t = 2 if d % 4 == 1 else 1
    if d > 0:
        a, b = pell(d)
        U = 2 * a + 1
        bound = isqrt(t * t * M * U // d) + 1
    else:
        bound = isqrt(t * t * M // abs(d))
    for b in range(1, bound + 1):
        if not b % q:
            continue
        for sig in [1, -1] if d > 0 else [1]:
            a2 = d * b * b + t * t * sig * M
            if a2 >= 0 and isqrt(a2) ** 2 == a2:
                return False
    return True


@cache
def tors(d, h):
    # Find a large split prime P with [P]^(h/5) nontrivial.  For a
    # generator g of P^h we prove this by exhibiting, for each unit class,
    # a residue obstruction to g*unit being a fifth power.  Then Cl[5]
    # has order 5: the 5-part of ord(P) is the full 5-part of h.
    # g and all representatives here are units at odd q <= 999.
    for q in Q:
        if pow(d, (q - 1) // 2, q) != 1:
            continue
        g = gen(d, q, h)
        if g is None:
            continue
        units = [power(pell(d), i, d) for i in range(5)] if d > 0 else [(1, 0)]
        if all((any((not local5(mul(g, u, d), d, p) for p in AUX if d % p)) for u in units)):
            return g
    raise ArithmeticError(('failed to find a class generator', d))


def local5(v, d, q):
    a, b = v
    assert norm(v, d) % q
    if d % q == 0:
        return q % 5 != 1 or pow(a, (q - 1) // 5, q) == 1
    deg = 1 if pow(d, (q - 1) // 2, q) == 1 else 2
    n = q ** deg - 1
    return n % 5 != 0 or power(v, n // 5, d, q) == (1, 0)


@cache
def images(d):
    return set((power((a, b), 5, d, 25) for a in range(5) for b in range(5)))


@cache
def classes(d, s):
    D = d if d % 4 == 1 else 4 * d
    h = classno(D)
    units = [power(pell(d), e, d) for e in range(5)] if d > 0 else [(1, 0)]
    if h % 5 == 0:
        g = tors(d, h)
        # P_2^h/5 nonprincipal implies P_2 not in 5 Cl.
        if s:
            assert unrepresented(d, 2, h // 5)
        units = [mul(u, power(g, e, d), d) for e in range(5) for u in units]
    elif s:
        # If (alpha)=P^h, alpha^2/2^h generates (P/Pbar)^h.
        g = gen(d, 2, h)
        assert g
        v = power(mul(g, g, d), pow(h, -1, 5), d)
        a = -h * pow(h, -1, 5) % 5
        v = (v[0] << a, v[1] << a)
        units += [mul(u, c, d) for c in (v, (v[0], -v[1])) for u in units]
    assert units[0] == (1, 0)
    return units[1:]


@cache
def local_list(d, s, w):
    ans = classes(d, s)
    for q in range(3, w + 1, 2):
        if w % q or not prime(q):
            continue
        if q == 5:
            # Congruence to a fifth power mod 25 is sufficient for a unit:
            # the 5-adic logarithm sends 1+25O into 5 log(1+5O).
            ans = [(a, b) for a, b in ans if (a % 25, b % 25) in images(d % 25)]
        else:
            ans = [v for v in ans if local5(v, d, q)]
    return ans


@cache
def square25():
    return {x * x % 25 for x in range(25)}


@cache
def ok25(u, d, m, ram):
    for v in images(d):
        a, b = mul(v, u, d, 25)
        if b == m and a in square25() and (not ram or a % 5):
            return True
    return False


@cache
def roots(d, q):
    return [i for i in range(q) if i * i % q == d % q]


@cache
def possible(d, q, nonsquare):
    # T=X^2/M has the same square class as M unless T=0.
    tau = [i for i in range(q) if not i or (pow(i, (q - 1) // 2, q) != 1) == nonsquare]
    rs = roots(d, q)
    if rs:
        assert q % 5 == 1 and len(rs) == 2
        return {(pow(t + rs[0], (q - 1) // 5, q), pow(t + rs[1], (q - 1) // 5, q)) for t in tau}
    return {power((t, 1), (q * q - 1) // 5, d, q) for t in tau}


@cache
def aux5(a, b, d, q, M):
    # At a split prime each zero component is allowed. At an inert
    # prime compare the fifth-power characters of T+sqrt(d) and v/M.
    rs = roots(d, q)
    assert M and d and (a * a - b * b * d) % q
    if rs and q % 5 == 4:
        return True
    A = possible(d, q, pow(M, (q - 1) // 2, q) != 1)
    iv = pow(M, -1, q)
    if rs:
        x = pow((a + b * rs[0]) * iv, (q - 1) // 5, q)
        y = pow((a + b * rs[1]) * iv, (q - 1) // 5, q)
        return (x, y) in A or (x, 0) in A or (0, y) in A
    return power((a * iv % q, b * iv % q), (q * q - 1) // 5, d, q) in A


def through(v, d, w, M, lo, hi):
    for q in AUX:
        if lo <= q <= hi and w % q:
            if not aux5(v[0] % q, v[1] % q, d % q, q, M % q):
                return False
    return True


def expected(w):
    grid = set()
    for sign in (-1, 1):
        for rho in (21, 23, 7, 29, 11, 13, 17, 19):
            if w > {11: 737, 13: 999}.get(rho, 225):
                continue
            js = [0, *range(20, 40)]
            if rho in (11, 13, 17, 19):
                js.append(rho)
            grid.update(((sign * w, rho, j) for j in js))
    return grid


def audit(path):
    t = Counter()
    seen = {}
    counts = Counter()
    with ZipFile(path) as z:
        names = {info.filename.replace(chr(92), '/'): info for info in z.infolist()}
        assert len(names) == len(z.infolist())
        root = 'bounds45/' if 'bounds45/manifest.json' in names else ''
        for i, w in enumerate(range(1, 1000, 2)):
            file = names[root + f'ok/{i:06d}.json']
            obj = json.loads(z.read(file))
            assert obj['task'] == w
            grid = expected(w)
            odd = w
            for q in range(3, isqrt(w) + 1, 2):
                while odd % (q * q) == 0:
                    odd //= q * q
            fields = set()
            for line in obj['result']['raw'].splitlines():
                if line.startswith('FIELD '):
                    k, d, s, D, h, cyc, rank, tor, alts = json.loads(line[6:])
                    counts[k] += 1
                    if (k, d) in seen:
                        assert seen[k, d] == (D, h, cyc, rank, tor)
                    seen[k, d] = (D, h, cyc, rank, tor)
                    if k == 5:
                        assert d != 1 and (d if d % 4 == 1 else 4 * d) == D
                        assert tor == {-1: 4, -3: 6}.get(d, 2)
                        assert h == classno(D)
                        assert (d, s) not in fields
                        fields.add((d, s))
                        assert len(classes(d, s)) == sum((a[-2] for a in alts))
                        assert len(local_list(d, s, w)) == sum((a[-1] for a in alts))
                    else:
                        assert k == 4 and d > 1 and (D == kdisc(d))
                    continue
                if not line.startswith('ROW '):
                    continue
                (a, r, j), stage, *data = json.loads(line[4:])
                grid.remove((a, r, j))
                t[stage] += 1
                if not j % 5 and w in (1, 243):
                    assert stage == 1
                    continue
                if a > 0 and j % 2 == 0 and (odd == 1):
                    assert stage == 2
                    continue
                d = odd * (1 if a > 0 else -1) * (1 + j % 2)
                s = int(j == 0 and pow(a, r, 16) == 1)
                assert (d, s) in fields
                M = isqrt((1 << j) * w ** r // abs(d))
                assert M * M * abs(d) == (1 << j) * w ** r
                V = local_list(d, s, w)
                V = [v for v in V if ok25((v[0] % 25, v[1] % 25), d % 25, M % 25, w % 5 == 0) and through(v, d, w, M, 3, 101)]
                if not V:
                    assert stage == 3, (a, r, j, stage)
                    continue
                if a >= 727 and r == 13:
                    V = [v for v in V if through(v, d, w, M, 102, 499)]
                    if not V:
                        assert stage == 4, (a, r, j, stage)
                        continue
                assert stage == 5 and len(data[1]) == len(V), (a, r, j, stage, len(V))
            assert not grid
    assert t == {1: 100, 2: 834, 3: 54976, 4: 22, 5: 11232}
    assert counts == {5: 2101, 4: 1919}
    assert sum((k == 5 for k, d in seen)) == 1615
    assert sum((k == 4 for k, d in seen)) == 1919
    print('PASS. Quadratic class numbers for 1615 radicands, 2101 field records.')
    print('PASS. Quintic discriminants for 1919 radicands.')
    print('PASS. Counts by stage in the four rows combined', dict(sorted(t.items())))
    print('The quadratic sieve was recomputed through the size of each stage 5 list.')
    print('This script does not recompute quintic class groups, quintic local tests or pair exclusions.')

if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit('Usage: python -B quadratic_audit.py bounds45.zip')
    audit(sys.argv[1])
