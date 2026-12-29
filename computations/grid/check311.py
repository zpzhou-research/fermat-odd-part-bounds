"""Independent check of Proposition 8.9 on V^2 = X^5 + 33.

If 701[Q-infinity] has degree 0 or 1 in reduced form, its negative
is [R-infinity] for a point R, possibly infinity. Thus 701Q + R is
linearly equivalent to 702 infinity. Some nonzero function A - B V
with deg A <= 351 and deg B <= 348 must vanish to order >= 701 at Q.
These bounds follow from the pole orders 2 and 5 of X and V. We check
that no such function exists, without performing Jacobian additions.
"""
from collections import Counter
from math import comb


def count_points(q):
    # Both primes are 3 modulo 4. Enumerate the squares in F_q[i], i^2 = -1.
    assert q % 4 == 3
    pairs = [(a, b) for a in range(q) for b in range(q)]
    squares = Counter(((a*a - b*b) % q, 2*a*b % q) for a, b in pairs)
    n2 = 1
    for a, b in pairs:
        real = a**5 - 10*a**3*b**2 + 5*a*b**4 + 33
        imag = 5*a**4*b - 10*a*a*b**3 + b**5
        n2 += squares[real % q, imag % q]
    points = [(x, y) for x, y in pairs if (y*y - x**5 - 33) % q == 0]
    n1 = 1 + len(points)
    order, rem = divmod(n1*n1 + n2, 2)
    assert not rem
    print(f"q={q}: n1={n1} n2={n2} #J={order-q}")
    return points, (n1, n2, order-q)


def remainder(a, b):
    """Remainder over F_311. Store coefficients in increasing order."""
    r = a.copy()
    inverse = pow(b[-1], -1, 311)
    while len(r) >= len(b):
        shift = len(r) - len(b)
        c = r[-1]*inverse % 311
        for i, value in enumerate(b):
            r[shift+i] = (r[shift+i] - c*value) % 311
        while r and not r[-1]:
            r.pop()
    return r


def determinant(w):
    """Eliminate the coefficients of B, using only F_311."""
    n = 349
    matrix = [[w[352+i-j] for j in range(n)] for i in range(n)]
    det = 1
    for j in range(n):
        k = next((i for i in range(j, n) if matrix[i][j]), None)
        if k is None:
            return 0
        if k != j:
            matrix[j], matrix[k] = matrix[k], matrix[j]
            det = -det
        pivot = matrix[j][j]
        det = det * pivot % 311
        inv = pow(pivot, -1, 311)
        row = matrix[j][j+1:]
        for i in range(j+1, n):
            scale = matrix[i][j] * inv % 311
            if scale:
                matrix[i][j:] = [0] + [
                    (x - scale*y) % 311 for x, y in zip(matrix[i][j+1:], row)
                ]
    return det


def check_multiple(u):
    # At Q=(s,t) use T=X/s-1 and W=V/t, so W(0)=1. For u=s^5,
    # W^2 = 1 + u*((1+T)^5-1)/(u+33). Solve one coefficient at a time.
    ratio = u * pow(u+33, -1, 311) % 311
    w = [1]
    for j in range(1, 701):
        cross = sum(w[i]*w[j-i] for i in range(1, j))
        w.append((ratio*comb(5, j) - cross) * pow(2, -1, 311) % 311)
    det = determinant(w)
    assert det, u
    print(f"u = {u:3d}   determinant = {det:3d}")

    # Independent check of the reduced degree by polynomial division.
    while not w[-1]:
        w.pop()

    # Put M=T^701. Each Euclidean remainder r=C M + D w has coprime
    # C,D by the invertible row operations. Inductively deg D equals
    # 701 minus the preceding remainder degree (start with D=1 for w).
    a, r = [0]*701 + [1], w
    while len(r) > 353:
        a, r = r, remainder(a, r)
    assert len(r)-1 == 352 and len(a)-1 >= 353, u
    # Hence deg D <= 348. A = E M + B w with the stated degree bounds
    # gives A D = B r modulo M, hence equality since both degrees are
    # at most 700. Thus E D = B C, so D divides B and r divides A.
    # As deg A < 352, this forces A = B = 0.


def main():
    _, data = count_points(7)
    assert data == (8, 50, 50)
    points, data = count_points(311)
    assert data == (271, 96823, 121*701)
    assert all(s and t for s, t in points)
    groups = Counter(pow(s, 5, 311) for s, t in points)
    assert len(groups) == 27 and set(groups.values()) == {10}
    for u in sorted(groups):
        check_multiple(u)
    print("PASS: reduced degrees 0, 1, 2 for 701[Q-infinity]: 0, 0, 270.")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O.")
    main()
