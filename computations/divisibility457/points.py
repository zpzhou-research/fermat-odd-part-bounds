"""Count by trace and norm. No construction of a quadratic extension."""

from math import isqrt
import numpy as np


def packets(q):
    assert q not in (2, 5, 7) and all(q % d for d in range(2, isqrt(q) + 1))
    I = np.arange(q, dtype=np.int64)
    squares = np.unique(I**2 % q)
    leg = -np.ones(q, dtype=np.int64)
    leg[squares], leg[0] = 1, 0
    # U has characteristic polynomial X^2-sX+n.
    # Each irreducible pair contributes two roots and each double root one.
    s, n = np.indices((q, q), dtype=np.int64).reshape(2, -1)
    mult = 1 - leg[(s * s - 4 * n) % q]
    s, n = np.repeat(s, mult), np.repeat(n, mult)
    assert len(s) == q * q
    # U^k = r_k U + t_k
    r, t = np.ones_like(s), np.zeros_like(n)
    for k in range(2, 6):
        r, t = (r * s + t) % q, (-r * n) % q
        if k == 3:
            r3, t3 = r, t
    records = set()
    count = 0
    for b in range(q):
        a = squares[(squares**2 + b**5) % q != 0]
        count += len(a)
        values = -(I**5 + 5 * b * I**3 + 5 * b * b * I)
        t1 = -leg[(values[None, :] - 2 * a[:, None]) % q].sum(axis=1)
        # The norm does not see the overall minus sign.
        R = (r + 5 * b * r3 + 5 * b * b) % q
        T = (t + 5 * b * t3) % q
        norm = (R * R * n + R * T * s + T * T) % q
        tr = (R * s + 2 * T) % q
        for aa, one in zip(a, t1):
            x = int(aa)
            two = -int(leg[(norm + 2 * x * tr + 4 * x * x) % q].sum())
            if q % 5 in (1, 4):
                v, rem = divmod(int(one) ** 2 - two - 4 * q, 2)
                assert not rem
                pair = (int(one) % 7, v % 7)
            else:
                assert one == 0 and two % 2 == 0
                pair = ((two // 2) % 7,)
            if q == 3:
                print("q=3: a, b, t1, t2, residue", x, b, int(one), two, pair)
            records.add((pair, x))
    return count, records


def run():
    allowed = {}
    for q in (3, 11, 13, 19, 29, 31, 41, 59, 71, 151):
        count, records = packets(q)
        assert count == (q * q - 1) // 2
        smooth = {t for t, x in records}
        split = q % 5 in (1, 4)
        norm = q if split else q * q
        v = (1 + norm) * (1 if norm % 5 == 1 else -1)
        node = (2 * v % 7, v * v % 7) if split else (v % 7,)
        allowed[q] = smooth | {node}
        print(
            "q, smooth inputs, distinct tuples, nodal value",
            q,
            count,
            len(smooth),
            node,
        )
        if q == 3:
            assert node != (3,)
            assert {x for t, x in records if t == (3,)} == {0}
        if q in (11, 31):
            assert node != (0, 0)
            assert {x for t, x in records if t == (0, 0)} == {0}
        if q in (3, 11, 29, 41, 59, 71, 151):
            assert node not in smooth
        if q == 11:
            assert not {(4, 4), (1, 2)} & allowed[q]
        if q == 29:
            assert (4, 4) not in allowed[q]
    return allowed
