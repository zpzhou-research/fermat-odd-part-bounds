"""Standalone numerical replay for (4,5,11). See docs/THEORY.md for hypotheses and proof obligations."""
from __future__ import annotations
import math
from functools import lru_cache
B0 = [0, 11] + list(range(20, 40))


def decode_label(w, j):
    """Recover the least exponent a, its step, and the unscaled field radicand from the signed label."""
    if type(w) != int or type(j) != int or abs(w) > 4999 or (not w) or (w % 2 == 0) or (j not in B0):
        raise ValueError((w, j))
    a = 0 if not j else 1 if j == 11 else 2 + (11 * j - 2) % 20
    return (a, 0 if j < 20 else 20, abs(w) << j % 5)


def key(m):
    """Valuation vector modulo fifth powers, up to a nonzero scalar in F5."""
    ll = []
    p = 2
    while p * p <= m:
        u = 0
        while m % p == 0:
            u += 1
            m //= p
        if u % 5:
            ll.append((p, u % 5))
        p += 1
    if m != 1:
        ll.append((m, 1))
    return min((tuple(((p, k * i % 5) for p, i in ll)) for k in range(1, 5)))


def primes(n):
    return [p for p in range(2, n + 1) if all((p % k for k in range(2, math.isqrt(p) + 1)))]


def squarefree_kernel(n):
    for i in range(2, math.isqrt(abs(n)) + 1):
        while not n % (i * i):
            n //= i * i
    return n


def mul(x, y, d, p=0):
    a, b = x
    c, e = y
    r, s = (a * c + b * e * d, a * e + b * c)
    if p:
        return (r % p, s % p)
    return (r, s)


def power(x, e, d, p=0):
    y = (1, 0)
    while e:
        if e & 1:
            y = mul(x, y, d, p)
        x = mul(x, x, d, p)
        e //= 2
    return y


@lru_cache(None)
def modular_root(q, a):
    return next((x for x in range(q) if (x * x - a) % q == 0), None)


def fifth(a, b, d, q):
    s = modular_root(q, d % q)
    if s != None:
        return all((pow((a + j * b * s) % q, (q - 1) // math.gcd(5, q - 1), q) <= 1 for j in [-1, 1]))
    return power((a, b), (q * q - 1) // math.gcd(q * q - 1, 5), d, q) in ((1, 0), (0, 0))
DETECTION_PRIMES = [p for p in primes(601) if p % 5 in (1, 4)]


def detect(d, x):
    """Find a residue field witnessing a non-fifth power. A failed search proves nothing."""
    a, b = x
    return next((p for p in DETECTION_PRIMES if d * (a * a - d * b * b) % p and (not fifth(a % p, b % p, d % p, p))), 0)


def require(b, s='input'):
    if not b:
        raise ValueError(s)


@lru_cache(None)
def split_data(d):
    """Minkowski bound in degree two, rounded upwards. Use 2/pi < 2/3 for negative discriminant."""
    T = int(d % 4 == 1)
    U = (1 - d) // 4 if T else -d
    D = abs(T * T - 4 * U)
    b = math.isqrt(D) + 1
    bounds = b // 2 if d > 0 else (2 * b + 2) // 3
    ps = primes(bounds)
    rs = {}
    for q in ps:
        rr = [x for x in range(q) if (x * (x - T) + U) % q == 0]
        if len(rr) == 2:
            rs[q] = rr[0]
    return (T, U, ps, rs)


def quadratic_classes(d, rec):
    """Recompute the F5 rank and certify a complete list of virtual fifth units modulo fifth powers."""
    require(d != 0 and d == squarefree_kernel(d) and (d not in [-3, -1, 1]))
    B, g = rec
    T, U, ps, rs = split_data(d)
    A = []
    for a, b in B:
        require(math.gcd(a, b) == 1)
        n = abs(a * a + T * a * b + b * b * U)
        row = []
        require(n > 0)
        for p in ps:
            e = 0
            while n % p == 0:
                e += 1
                n //= p
            if p in rs:
                row.append(e if (a + rs[p] * b) % p == 0 else -e)
        require(n == 1, 'norm')
        A.append(row)
    k = 0
    for i in range(len(rs)):
        h = next((j for j in range(k, len(A)) if A[j][i] % 5), None)
        if h == None:
            continue
        A[h], A[k] = (A[k], A[h])
        for j in range(k + 1, len(A)):
            a0, b0 = (A[k][i], A[j][i])
            A[j] = [(a0 * x - b0 * y) % 5 for x, y in zip(A[j], A[k])]
        k += 1
    r = len(rs) - k
    require(r in [0, 1] and len(g) == r + (d > 0), 'missing L-generator')
    if d > 0:
        a, b = g[0]
        require(abs(a * a - d * b * b) == 1 and detect(d, (a, b)), 'unit')
    if r:
        a, b = g[-1]
        n = abs(a * a - d * b * b)
        require(math.gcd(a, b) == 1 and math.gcd(n, 10 * d) == 1 and any((i ** 5 == n for i in range(1, 181))))
        require(all((detect(d, mul((a, b), power(g[0], j, d), d)) for j in range(5 if d > 0 else 1))))
    V = [(1, 0)]
    for h in g:
        s = list(V)
        for k in range(4):
            s = [mul(v, h, d) for v in s]
            V.extend(s)
    require(len(V) == len(set(V)))
    return V


@lru_cache(64)
def fifth_power_images(d, p):
    """Direct enumeration in the quadratic algebra. Modulo 25 a fifth power only depends on the input modulo 5."""
    limit = 5 if p == 25 else p
    images = set()
    for r in range(limit):
        for s in range(limit):
            constant = r ** 5 + 10 * d * r ** 3 * s ** 2 + 5 * d ** 2 * r * s ** 4
            radical = 5 * r ** 4 * s + 10 * d * r ** 2 * s ** 3 + d ** 2 * s ** 5
            images.add((constant % p, radical % p))
    return images


@lru_cache(None)
def quadratic_basis(p, d):
    require(d % p != 0)
    for n in range(1, p):
        for x in range(1, p):
            if (n * x * x - d) % p == 0:
                return (n, x)
    raise ValueError()


def allowed_fourth_powers(d, p, M, v):
    """Images of X^4 allowed by a fixed quadratic class. A non-unit representative imposes no test here."""
    if p % 5 not in (1, 4):
        return {pow(x, 4, p) for x in range(p)}
    a, b = v
    div = (a * a - d * b * b) % p
    if div == 0:
        return {pow(x, 4, p) for x in range(p)}
    c = pow(div, -1, p)
    if p > 61:
        ans = set()
        for r in range((p + 1) // 2):
            x0 = c * (a * r * r - b * M * d) % p
            y0 = c * (a * M - b * r * r) % p
            if fifth(x0, y0, d % p, p):
                ans.add(pow(r, 4, p))
        return ans
    n, x = quadratic_basis(p, d % p)
    F = fifth_power_images(n, p)
    return {pow(r, 4, p) for r in range(p) if (c * (a * r * r - b * M * d) % p, x * c * (a * M - b * r * r) % p) in F}
