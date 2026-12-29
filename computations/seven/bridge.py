"""Signed triples for Theorem 1.1(i) and factor degrees at 3 in Appendix B.1."""
from math import gcd


# Coefficients are in increasing order of degree.
def trim(f, q):
    r = [a % q for a in f]
    while r and not r[-1]:
        r.pop()
    return r


def rem(f, g, q):
    f = trim(f, q)
    inv = pow(g[-1], -1, q)
    while len(f) >= len(g):
        c = f[-1] * inv
        for i, a in enumerate(g):
            f[i - len(g)] -= c * a
        f = trim(f, q)
    return f


def poly_gcd(f, g, q):
    f, g = trim(f, q), trim(g, q)
    while g:
        f, g = g, rem(f, g, q)
    return f


def degrees(f, q):
    """poly_gcd(f, T^(q^d) - T) collects all distinct factors of degree dividing d."""
    f = trim(f, q)
    u, result = [0, 1], []
    for d in range(1, len(f)):
        # Raise u to q by substituting T^q for T over F_q.
        powers = [0] * (q * len(u) + 2)
        powers[:q * len(u):q] = u
        u = rem(powers, f, q)
        powers[1] -= 1
        n = len(poly_gcd(f, powers, q)) - 1 - sum(e for e in result if d % e == 0)
        assert n >= 0 and n % d == 0
        result.extend([d] * (n // d))
        if sum(result) == len(f) - 1:
            return tuple(result)
    raise ValueError("Repeated factor or constant polynomial")


def fibre(eta):
    return [eta, -4 * eta, 0, 0, 0, 56, 56, 80, 100]


def small_triples():
    triples = [(3, -2, 1), (71, -17, 2), (2213459, 1414, 65),
               (15312283, 9262, 113), (21063928, -76271, 17)]
    for x0, y, z in triples:
        for x in (x0, -x0):
            assert gcd(x, y, z) == 1 and x*y*z and x*x + y**3 == z**7
    residues = [abs(x) % 16 for x, _, _ in triples]
    assert residues == [3, 7, 3, 11, 8]
    assert set(residues).isdisjoint(t*t % 16 for t in range(16))
    print("Ten signed triples and the square test modulo 16 verified.")


def local_degrees():
    assert degrees([14, 14, 20, 25], 3) == (3,)  # psi
    assert degrees([-1, 2, 2, 4, 10], 3) == (4,)  # g
    # Norm of 1 - 4a at a root of g, from 4^4 g(1/4) / 10.
    assert sum(c * 4**(4 - j) for j, c in enumerate([-1, 2, 2, 4, 10])) == -70
    assert -7 % 3 == 2
    assert degrees(fibre(2), 3) == (1, 2, 5)
    for u in (1, 2):
        assert degrees([u, 0, 0, 0, 0, 56], 3) == (1, 4)
        assert degrees([0, -u, 0, 0, 0, 0, 0, 0, 25], 3) == (1, 1, 6)
    print("Factor degrees for ordinary and scaled reductions at 3 verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    small_triples()
    local_degrees()
