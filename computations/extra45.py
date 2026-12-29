"""The two elementary congruence checks for (4,5,p) with w <= 4999."""
from math import gcd, isqrt


LIMIT = 4999
MODULI = (32, 3, 7, 11, 13, 17, 25, 31, 41, 61, 241)


def even_y():
    """If z = H^2 and y is even, retain H and the class of p modulo 60."""
    pairs = [(H, p) for H in range(2, isqrt(LIMIT) + 1) if H % 8 in (1, 7)
             for p in range(61, 121) if gcd(p, 60) == 1]
    assert len(pairs) == 256
    counts = []
    for q in (11, 25, 31):
        squares = {x*x % q for x in range(q)}
        sums = set()
        for r in range(q):
            for s in range(q):
                if gcd(r, s, q) == 1 and (r**5 - 8*s**5) % q in squares:
                    sums.add((r**5 + 8*s**5) % q)
        pairs = [(H, p) for H, p in pairs
                 if pow(H if H % 8 == 1 else -H, p, q) in sums]
        counts.append(len(pairs))
    assert counts == [72, 28, 12]
    assert {H for H, _ in pairs} == {7, 39}
    assert {p % 60 for H, p in pairs if H == 39} == {13, 23, 43, 53}
    print("Even y: 256 cases, then", counts, "leaving H = 7 or 39")
    print("For H = 39 all surviving exponents are 3 modulo 5.")


def allowed_pairs(q):
    """All (h, F) modulo q for which some r makes rG a square."""
    squares = {x*x % q for x in range(q)}
    pairs = set()
    for r in range(q):
        for h in range(q):
            F = 5*r**4 + 10*h*r*r + h*h
            G = r**4 + 10*h*r*r + 5*h*h
            if r*G % q in squares:
                pairs.add((h, F % q))
    return pairs


def odd_y():
    """Treat odd-y squares and the trivial fifth-power class together."""
    # The least possible prime factor of k is 11, and k < 11^2.
    ks = [k for k in range(3, isqrt(LIMIT) + 1, 2)
          if k % 5 in (1, 4) and all(k % d for d in range(2, isqrt(k) + 1))]
    assert ks == [11, 19, 29, 31, 41, 59, 61]
    factors = [(k, w1) for k in ks for w1 in range(1, LIMIT//(k*k) + 1, 2)
               if gcd(k, w1) == 1]
    assert len(factors) == 35
    tables = {q: allowed_pairs(q) for q in MODULI}
    survivors = [0] * (len(MODULI) + 1)
    for k, w1 in factors:
        c = gcd(5, w1)
        for p in range(241, 481):
            if gcd(p, 240) != 1:
                continue
            for epsilon, sigma in ((1, 1), (-1, 1), (-1, -1)):
                F = sigma*c*k**p
                for a in range(241):
                    survivors[0] += 1
                    base = epsilon * (2**a) * w1
                    for j, q in enumerate(MODULI, 1):
                        # Reduce before dividing exactly, even when 5 divides q.
                        h, rem = divmod(pow(base, p, q*c*c), c*c)
                        assert rem == 0
                        if (h, F % q) not in tables[q]:
                            break
                        survivors[j] += 1
                    else:
                        raise ValueError(("unresolved", k, w1, p, epsilon, sigma, a))
    assert survivors == [1619520, 123056, 92304, 42920, 19980, 6980,
                         1378, 312, 152, 20, 8, 0]
    print("Odd y: initial count and survivors after each modulus", survivors)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O.")
    even_y()
    odd_y()
    print("PASS elementary congruences through w = 4999.")
