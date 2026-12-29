"""Independent Brandt spaces in the basis 1,h,g,hg. Requires NumPy."""

from collections import defaultdict
from functools import cache
from itertools import product
from math import isqrt
import numpy as np

if not __debug__:
    raise RuntimeError("Use Python without -O")


def add(*z):
    return sum(a for a, b in z), sum(b for a, b in z)


def neg(x):
    return -x[0], -x[1]


def t(x):
    return x[1], sum(x)


def square(x):
    a, b = x
    return a * a + b * b, 2 * a * b + b * b


def trace(x):
    return 2 * x[0] + x[1]


def half(x):
    return x[0] // 2, x[1] // 2


def elements(pi):
    # 4*nrd = u^2+v^2+s^2+r^2 with
    # u=2A+B-tD, v=2C+D+tB, s=B/t, r=D/t.
    bound = 4 * trace(pi)
    k = isqrt(bound)
    # Tr((a+b*t)^2) = a^2+(a+b)^2+2*b^2.
    coords = [
        (x, square(x))
        for x in product(range(-k, k + 1), repeat=2)
        if trace(square(x)) <= bound
    ]
    target = add(pi, pi, pi, pi)
    pairs = defaultdict(list)
    for x, sx in coords:
        for y, sy in coords:
            val = add(sx, sy)
            if trace(val) <= bound:
                pairs[val].append((x, y))
    for y, sr in pairs.items():
        uv = pairs.get(add(target, neg(y)))
        if not uv:
            continue
        for s, r in sr:
            B, D = t(s), t(r)
            ua, vc = add(t(D), neg(B)), neg(add(D, t(B)))
            for u, v in uv:
                a, c = add(u, ua), add(v, vc)
                if any(i % 2 for i in a + c):
                    continue
                yield half(a), B, half(c), D


class Lines:
    """O/(p), O/(sqrt5)^3, or a split residue field with image c of t.
    When p=25 encode a+b*t by (a+13*b mod 25, b mod 5)."""

    def __init__(self, p, mode="inert", c=0):
        self.p, self.mode, self.c = p, mode, c
        if mode == "ramified":
            assert p == 25
            # (t-13)^2 = -155-25(t-13).
            n, e0, e1 = 125, -155, -25
        elif mode == "split":
            assert (c * c - c - 1) % p == 0
            n, e0, e1 = p, 0, 0
        else:
            n, e0, e1 = p * p, 1, 1
        self.n = n
        b, a = np.divmod(np.arange(n, dtype=np.int64), p)
        d = n // p
        self.plus = (a[:, None] + a) % p + p * ((b[:, None] + b) % d)
        self.mul = (a[:, None] * a + e0 * b[:, None] * b) % p + p * (
            (a[:, None] * b + b[:, None] * a + e1 * b[:, None] * b) % d
        )
        units = np.flatnonzero((self.mul == 1).any(axis=1))
        self.unit = np.zeros(n, dtype=bool)
        self.unit[units] = True
        self.idx = np.full((n, n), -1, dtype=np.int32)
        reps = []
        for i in range(n):
            for j in np.flatnonzero(self.idx[i] < 0):
                if self.idx[i, j] >= 0 or not (self.unit[i] or self.unit[j]):
                    continue
                self.idx[self.mul[i, units], self.mul[j, units]] = len(reps)
                reps.append((i, j))
        self.x, self.y = np.array(reps).T
        self.size = len(reps)
        assert np.all((self.idx >= 0) == (self.unit[:, None] | self.unit[None, :]))
        self.make_splitting()

    def enc(self, z):
        a, b = z
        if self.mode == "split":
            return (a + b * self.c) % self.p
        if self.mode == "ramified":
            return (a + 13 * b) % 25 + 25 * (b % 5)
        return a % self.p + self.p * (b % self.p)

    def make_splitting(self):
        # H companion of X^2-X+1. G=(a,b;c,-a), c=b-a+t.
        m, s = self.mul, self.plus
        self.minus = (s == 0).argmax(axis=1)
        phi = self.enc((0, 1))
        for a in range(self.n):
            cs = s[s[self.minus[a]], phi]
            choices = np.flatnonzero(
                s[m[a, a], m[np.arange(self.n), cs]] == self.minus[1]
            )
            if len(choices):
                b = int(choices[0])
                c = int(cs[b])
                break
        else:
            raise ArithmeticError("No splitting")
        I = (1, 0, 0, 1)
        H = (0, self.minus[1], 1, 1)
        G = (a, b, c, self.minus[a])
        HG = (self.minus[c], a, s[a, c], s[b, self.minus[a]])
        self.basis = np.array([I, H, G, HG])
        U = self.basis.copy()
        for j in range(4):
            k = j + np.flatnonzero(self.unit[U[j:, j]])[0]
            U[[j, k]] = U[[k, j]]
            inv = np.flatnonzero(m[U[j, j]] == 1)[0]
            row = m[U[j], inv]
            U[j + 1 :] = s[U[j + 1 :], self.minus[m[U[j + 1 :, j, None], row]]]

    def mat(self, q):
        m, s = self.mul, self.plus
        vals = [self.enc(x) for x in q]
        x = m[vals, self.basis.T]
        return tuple(s[s[x[:, 0], x[:, 1]], s[x[:, 2], x[:, 3]]])

    def perm(self, q):
        a, b, c, d = self.mat(q)
        s, m = self.plus, self.mul
        r = self.idx[s[m[a, self.x], m[b, self.y]], s[m[c, self.x], m[d, self.y]]]
        assert np.array_equal(np.sort(r), np.arange(self.size))
        return r

    def kernel_and_image(self, q):
        a, b, c, d = self.mat(q)
        assert self.mul[a, d] == self.mul[b, c]
        row = (a, b) if self.unit[a] or self.unit[b] else (c, d)
        col = (a, c) if self.unit[a] or self.unit[c] else (b, d)
        r = self.idx[self.minus[row[1]], row[0]]
        j = self.idx[col]
        assert (r < 0) == (j < 0)
        return r, j


@cache
def representatives(pi):
    a, b = pi
    if b == 0:
        assert a in (3, 13)
        L = Lines(a)
    else:
        p = a * a + a * b - b * b
        assert p in (11, 19, 31, 59)
        L = Lines(p, "split", (-a * pow(b, -1, p)) % p)
    buckets = defaultdict(list)
    for u in elements(pi):
        i, _ = L.kernel_and_image(u)
        assert i >= 0
        buckets[i].append(u)
    assert set(buckets) == set(range(L.size))
    assert all(len(rows) == 120 for rows in buckets.values())
    return [rows[-1] for rows in buckets.values()]


class Space:
    def __init__(self, level):
        self.P = P = Lines(level)
        self.Q = Q = Lines(25, "ramified")
        assert P.size == (5 if level == 2 else 1280) and Q.size == 150
        points = np.arange(P.size * Q.size).reshape(P.size, Q.size)
        canon = points.copy()
        units = list(elements((1, 0)))
        assert len(units) == len(set(units)) == 120
        for u in units:
            np.minimum(canon, P.perm(u)[:, None] * Q.size + Q.perm(u), out=canon)
        ids, inv, sizes = np.unique(canon, return_inverse=True, return_counts=True)
        self.dim = len(ids)
        self.i, self.j = np.divmod(ids, Q.size)
        self.point = inv.reshape(canon.shape).astype(np.int32)
        assert self.dim == (13 if level == 2 else 3200)
        assert np.array_equal(self.point[self.i, self.j], np.arange(self.dim))
        print(
            "level",
            level,
            "dimension",
            self.dim,
            "orbit sizes",
            np.unique(sizes, return_counts=True),
        )
        self.reverse = self.reversal()
        self.trace = self.lower()

    def reversal(self):
        P, Q = self.P, self.Q
        rows = {}
        # One primitive element per line at norm 2 or 32, no path factorization.
        for q in elements((P.p, 0)):
            i, k = P.kernel_and_image(q)
            if i >= 0 and i not in rows:
                rows[i] = self.point[k, Q.perm(q)]
                if len(rows) == P.size:
                    break
        assert len(rows) == P.size
        w = np.vstack([rows[i] for i in range(P.size)])[self.i, self.j]
        assert np.array_equal(w[w], np.arange(self.dim))
        for i, row in rows.items():
            assert np.array_equal(row, w[self.point[i]])
        return w

    def lower(self):
        P = self.P
        if P.p == 2:
            groups = [list(range(5))]
        else:
            L = Lines(16)
            fibers = defaultdict(list)
            for k, (x, y) in enumerate(zip(P.x, P.y)):
                u, v = [L.enc(divmod(int(r), 32)[::-1]) for r in (x, y)]
                fibers[L.idx[u, v]].append(k)
            assert len(fibers) == 320 and all(len(g) == 4 for g in fibers.values())
            groups = fibers.values()
        keys = set()
        for g in groups:
            keys.update(map(tuple, np.sort(self.point[g].T, axis=1)))
        rows = np.zeros((len(keys), self.dim), dtype=np.int32)
        for r, ids in enumerate(sorted(keys)):
            for j in ids:
                rows[r, j] += 1
        return rows

    @cache
    def hecke(self, pi):
        out = np.array(
            [
                self.point[self.P.perm(u)[self.i], self.Q.perm(u)[self.j]]
                for u in representatives(pi)
            ],
            dtype=np.int32,
        )
        assert len(out) == 1 + pi[0] ** 2 + pi[0] * pi[1] - pi[1] ** 2
        assert np.array_equal(
            np.sort(out[:, self.reverse], axis=0), np.sort(self.reverse[out], axis=0)
        )
        return out
