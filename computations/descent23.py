"""Lemma 3.8. Compute in the basis 1,T,T^2 using T^3=2-3T."""
from math import isqrt

ONE = (1, 0, 0)
T = (0, 1, 0)
UNIT = (1, -1, -1)


def product(x, y, q=None):
    a, b, c = x
    d, e, f = y
    cubic, quartic = b*f+c*e, c*f
    v = (a*d + 2*cubic,
         a*e + b*d - 3*cubic + 2*quartic,
         a*f + b*e + c*d - 3*quartic)
    return v if q is None else tuple(i % q for i in v)


def power(x, n, q):
    result = ONE
    for _ in range(n):
        result = product(result, x, q)
    return result


def norm(x):
    a, b, c = x
    d, e, f = product(x, T)
    g, h, i = product((d, e, f), T)
    return a*(e*i-f*h) - d*(b*i-c*h) + g*(b*f-c*e)


def roots(ell):
    assert ell > 1 and all(ell % d for d in range(2, isqrt(ell)+1))
    return [r for r in range(ell) if (r**3+3*r-2) % ell == 0]


def check():
    assert norm(T) == 2 and norm(UNIT) == 1 and not roots(947)
    total = 0
    for p, h, ell, root, gamma, q, d1, d2, shift, a, b in [
        (29, 7, 353, 228, (1,-4,6), 5743, 11, 1914, 638, 1912, 5542),
        (31, 5, 599, 390, (3,2,4), 61, 1, 155, 93, 52, 1),
        (37, 11, 619, 348, (-1,7,-3), 223, 1, 74, 0, 1, 183),
    ]:
        assert roots(ell) == [root] and norm(gamma) == ell
        assert all(q % d for d in range(2, isqrt(q)+1))
        step = power(T, 6*p, q)
        # Shifting k by d1 shifts the free unit exponent by shift.
        assert 0 < a < q and 0 < b < q
        assert power(step, d1, q) == product((a, 0, 0), power(UNIT, shift, q), q)
        assert power(UNIT, d2, q) == (b, 0, 0)
        row = product(power(T, (p*h-1)//2, q), power(gamma, 2*p, q), q)
        for i in range(d1):
            value = row
            for j in range(d2):
                assert value[2] != 0, (p, ell, i, j)
                value = product(value, UNIT, q)
            row = product(row, step, q)
        total += d1*d2
    assert total == 21283
    print(f"PASS Lemma 3.8: {total} nonzero coefficients.")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O.")
    check()
