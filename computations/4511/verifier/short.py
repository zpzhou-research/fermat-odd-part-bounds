"""Verify principal ideals by determinants, then intersect local conditions for every class."""
from collections import defaultdict
from functools import lru_cache
import math
import sys
import time

from .arithmetic import decode_label, key, quadratic_classes, primes, fifth_power_images, require, squarefree_kernel, allowed_fourth_powers


def absolute_norm(m, a, b, c):
    """Absolute determinant of multiplication by a+b*theta+c*theta^2 using fraction-free elimination."""
    G = [[0] * 5 for j in range(5)]
    for j in range(5):
        for k, x in enumerate([a, b, c]):
            G[(j + k) % 5][j] = x * (m if j + k >= 5 else 1)
    e = 1
    for i in range(4):
        if not G[i][i]:
            h = next((j for j in range(i + 1, 5) if G[j][i]))
            G[i], G[h] = (G[h], G[i])
        for j in range(i + 1, 5):
            for k in range(i + 1, 5):
                G[j][k] = (G[j][k] * G[i][i] - G[j][i] * G[i][k]) // e
        e = G[i][i]
    return abs(G[-1][-1])


@lru_cache(4000)
def residue_factors(p, n):
    rr = [(p, i) for i in range(1, p) if pow(i, 5, p) == n]
    if p % 5 == 4:
        r = rr[0][1]
        rr.extend(((p, b, r * r % p) for b in range(p) if (b * b + r * b - r * r) % p == 0))
    return rr
RELATION_PRIMES = primes(4010)


def principal(m, poly):
    """Reconstruct odd ideal valuations. Hensel-lift simple roots and check any remaining quadratic factor."""
    a, b, c = poly
    require(math.gcd(a, b, c) == 1)
    t = absolute_norm(m, a, b, c)
    require(t > 0)
    C = set()
    for p in RELATION_PRIMES:
        if t == 1:
            break
        if t % p:
            continue
        e = 0
        while not t % p:
            t //= p
            e += 1
        if 10 * m % p == 0:
            continue
        rr = residue_factors(p, m % p)
        for pid in rr:
            if len(pid) > 2:
                continue
            x = pid[1]
            if (a + b * x + c * x * x) % p:
                continue
            f = 1
            pp = p
            while f < e:
                x = x - (x ** 5 - m) // pp * pow(5 * x ** 4, -1, p) % p * pp
                pp *= p
                require((x ** 5 - m) % pp == 0)
                if (a + b * x + c * x * x) % pp:
                    break
                f += 1
            e -= f
            if f % 2:
                C.add(pid)
        if e:
            require(e > 0 and e % 2 == 0 and (p % 5 == 4) and c % p)
            z = (p, -b * pow(c, -1, p) % p, a * pow(c, -1, p) % p)
            require(z in rr)
            if e % 4:
                C.add(z)
    while t > 1 and math.gcd(t, m) > 1:
        t //= math.gcd(t, m)
    require(t == 1, 'outside bound')
    return C


def project_relations(m, Q, rows):
    """Use principal rational primes and eliminate all ideals above primes outside the requested set."""
    E = rows[:]
    for p in Q | {x[0] for row in E for x in row}:
        if p % 5 in (1, 4):
            E.append(set(residue_factors(p, m % p)))
    B = {}
    A = []
    for r in E:
        while r:
            extra = [k for k in r if k[0] not in Q]
            if not extra:
                A.append(r)
                break
            i = min(extra)
            if i not in B:
                B[i] = r
                break
            r = r ^ B[i]
    return A


@lru_cache(64)
def frobenius_choices(m, w, j, p):
    """Possible Frobenius signs for each value of X^4. The norm fixes the bit of any vanishing component."""
    r = residue_factors(p, m % p)
    N = w ** 11 * 2 ** j % p
    s = -(1 if w > 0 else -1) * pow(2, (j - 11 * (j % 5)) // 5, p) % p
    V = defaultdict(set)
    for y in range(p):
        v = (y ** 5 + N) % p
        b = set()
        zero = []
        for e in r:
            if len(e) == 2:
                f = (y - s * pow(e[1], 11, p)) % p
            else:
                u, h = e[1:]
                a, c = (1, 0)
                for _ in range(11):
                    a, c = (-c * h % p, (a + u * c) % p)
                a, c = (y - a * s, -c * s)
                f = (a * a + a * c * u + c * c * h) % p
            if f == 0:
                zero.append(e)
            elif pow(f, (p - 1) // 2, p) == p - 1:
                b.add(e)
        if zero:
            require(len(zero) == 1)
            if len(r) == 1:
                if pow(5 * pow(y, 4, p), (p - 1) // 2, p) == p - 1:
                    b.add(zero[0])
            elif len(b) % 2:
                b.add(zero[0])
        V[v].add(frozenset(b))
    return V


def admissible_mod_25(d, M, w, representative):
    """Compare both coordinates of X² + Mδ with v times a fifth power."""
    a, b = representative
    require((a * a - d * b * b) % 5, 'representative is not a unit above 5')
    for constant, radical in fifth_power_images(d % 25, 25):
        if (a * radical + b * constant - M) % 25:
            continue
        residue = (a * constant + b * radical * d) % 25
        if any(x * x % 25 == residue and (w % 5 or x % 5) for x in range(25)):
            return True
    return False


def compatible_signs(m, w, j, d, M, representative, auxiliary, relations):
    """Keep one global sign assignment but permit fresh local coordinates at each prime."""
    survivors = {frozenset()}
    seen = set()
    for q in auxiliary:
        seen.add(q)
        fourth_powers = allowed_fourth_powers(d, q, M, representative)
        by_value = frobenius_choices(m, w, j, q)
        choices = {signs for value in fourth_powers for signs in by_value[value]}
        active = [row for row in relations if all((prime[0] in seen for prime in row))]

        # Each set encodes the positions with negative character. A principal
        # relation requires an even number of negatives in its support.
        next_survivors = set()
        for prefix in survivors:
            for signs in choices:
                combined = prefix | signs
                if all(len(combined & row) % 2 == 0 for row in active):
                    next_survivors.add(combined)
        if not next_survivors:
            return False
        survivors = next_survivors
    return True


def verify_label(w, j, auxiliary, rows, representatives):
    """A single surviving fifth class, including the trivial class, defeats this witness."""
    m = decode_label(w, j)[2]
    d = squarefree_kernel(w * (1 + j % 2))
    M = math.isqrt(w ** 11 * 2 ** j // d)
    require(j >= 11 and m % 3125 != 0 and (pow(m, 4, 25) != 1) and key(m))
    require(len(set(auxiliary)) == len(auxiliary), 'repeated prime')
    require(all((q in RELATION_PRIMES and q <= 499 and 10 * m % q for q in auxiliary)), 'bad prime')
    relations = project_relations(m, set(auxiliary), rows)
    for representative in representatives:
        if not admissible_mod_25(d, M, w, representative):
            continue
        if compatible_signs(m, w, j, d, M, representative, auxiliary, relations):
            return False
    return True


def smallint(n, lo, hi):
    return type(n) is int and lo <= n <= hi


def verify_batch(batch, limit=4999, progress=False):
    """Check the explicit principal relations, every fifth class, then every local test."""
    L, K, T = batch
    require(isinstance(L, dict) and isinstance(K, dict) and isinstance(T, list), 'bad section')
    usedK = set()
    usedL = set()
    keys = set()
    V = {}
    F = {}
    next_tick = 0
    for ix, (w, j, Q) in enumerate(T):
        if progress and time.monotonic() >= next_tick:
            interactive = sys.stdout.isatty()
            print(f'Replaying short proofs {ix:>6}/{len(T)} | signed w {w:+5}, j={j:2}', end='\r' if interactive else '\n', flush=True)
            next_tick = time.monotonic() + (1 if interactive else 15)
        require(smallint(w, -limit, limit) and type(j) == int and (j >= 11), 'bad label')
        m = decode_label(w, j)[2]
        d = squarefree_kernel(w * (1 + j % 2))
        require((w, j) not in keys and isinstance(Q, list) and (len(Q) <= 100), 'duplicate or invalid label')
        require(all((type(q) == int for q in Q)), 'noninteger prime')
        if d not in V:
            rels, gens = L[str(d)]
            for row in list(rels) + list(gens):
                valid = len(row) == 2 and all(type(n) is int and n.bit_length() < 4096 for n in row)
                require(valid, 'bad quadratic input')
            V[d] = quadratic_classes(d, (rels, gens))
        if m not in F:
            rr = K[str(m)]
            require(all((len(row) == 3 and all((smallint(n, -10000, 10000) for n in row)) for row in rr)), 'bad relation')
            require(len(set(map(tuple, rr))) == len(rr), 'duplicate relation')
            F[m] = [principal(m, row) for row in rr]
        require(verify_label(w, j, Q, F[m], V[d]), f'unresolved short certificate ({w},{j})')
        keys.add((w, j))
        usedL.add(str(d))
        usedK.add(str(m))
    if progress:
        print(f'Replayed short proofs {len(T)}/{len(T)}'.ljust(60), flush=True)
    require(set(L) == usedL and set(K) == usedK, 'unused or missing field')
    return keys
