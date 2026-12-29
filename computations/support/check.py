"""Arithmetic checks for the support lemma and genus-six appendix.
Run with Python 3.10+ and SymPy. No external tables or saved results.
"""
from fractions import Fraction
from itertools import permutations, product
from math import comb, factorial, prod
from sympy import Matrix, Poly, cancel, diff, expand, hessian, resultant, symbols

if not __debug__:
    raise SystemExit("Run without -O.")


def quotient():
    a, b, X = symbols('a b X')
    u = X + a*b/X + b**2/X**2
    left = (4*X**3 + (a*X+b)**2)*diff(u, X)**2
    right = 4*(u**3-5*a*b*u-b*(a**3+7*b)) + (a*u+b)**2
    assert cancel(left-right) == 0
    for A, B, c4, delta in [
        (0, 0, a*(a**3-24*b), b**3*(a**3-27*b)),
        (-5*a*b, -b*(a**3+7*b), a*(a**3+216*b), b*(a**3-27*b)**3)
    ]:
        b2, b4, b6 = a**2, 2*A + a*b, 4*B + b**2
        b8 = a**2*B - a*b*A - A**2
        assert expand(b2**2 - 24*b4 - c4) == 0
        assert expand(-b2**2*b8 - 8*b4**3 - 27*b6**2 + 9*b2*b4*b6 - delta) == 0
    j_B = Fraction((-63)**3, -216)
    j_F = Fraction(1728*4*189**3, 4*189**3+27*702**2)
    assert j_B == j_F == Fraction(9261, 8)
    print("degree-three map and both sets of invariants verified")


def invariant_zero(F, variables):
    # Poonen--Schaefer--Stoll, Section 7.1. Expand the fourth power
    # of the determinant of differential operators, one row per copy of F.
    P = Poly(F, *variables)
    derivative = {m: c*prod(factorial(i) for i in m) for m, c in P.terms()}
    signs = {s: (-1)**sum(s[j] < s[i] for i in range(3) for j in range(i+1, 3))
             for s in permutations(range(3))}
    total = 0
    for group in product(signs, repeat=4):
        term = prod(signs[s] for s in group)
        for row in zip(*group):
            term *= derivative.get(tuple(row.count(i) for i in range(3)), 0)
        total += term
    assert total % 5184 == 0
    return total // 5184


def klein():
    # The plane quartic C_10 from Table 2. Lemma 7.7 supplies its j-map.
    x, y, z = variables = symbols("x y z")
    F = (x**3*y - x**3*z + 3*x**2*z**2 + 3*x*y**2*z + 3*x*y*z**2
         + 3*x*z**3 - y**4 + y**3*z + 3*y**2*z**2 - 12*y*z**3 + 3*z**4)
    I = invariant_zero(F, variables)
    H = hessian(F, variables)
    S = expand(-H.det()/54)
    grad = Matrix([diff(S, t) for t in variables])
    bordered = H.row_join(grad).col_join(grad.T.row_join(Matrix([[0]])))
    for i, known in enumerate([Fraction(-27*17**3, 2), Fraction(-3*73**3, 512)]):
        point = {x: 1, y: i, z: 0}
        assert F.subs(point) == 0
        S0 = S.subs(point)
        T0 = bordered.subs(point).det()/9
        j = T0**3/(I*S0**7)
        assert j == known
        print(f"C_10(1:{i}:0)   Psi_0={I}  Psi_6={S0}  Psi_14={T0}  j={j}")


def logs():
    X, T = symbols('X T')
    quartic = X**4-X**3+3*X**2+3*X+3
    assert expand(resultant(quartic, T*(X**2+X+2)-X**2, X)) == 53*T**4-50*T**3+30*T**2-9*T+9
    # Newton sums for the four parameters s used in D_2.
    a = [Fraction(t, 53) for t in [53, -50, 30, -9, 9]]
    S = [Fraction(4)]
    for m in range(1, 21*12+6):
        t = m*a[m] if m <= 4 else Fraction(0)
        S.append(-t - sum(a[k]*S[m-k] for k in range(1, min(4, m-1)+1)))
    def mod32(t):
        return t.numerator*pow(t.denominator, -1, 32) % 32
    first, second = [], []
    for d, e, scale in [(1,0,4), (2,0,2), (4,1,4), (5,1,1)]:
        c = [Fraction(scale*comb(7*n+e,n)*2**n,21*n+d) for n in range(13)]
        assert all(t.denominator % 2 for t in c)
        first.append(mod32(sum(c)))
        second.append(mod32(sum(t*S[21*n+d] for n, t in enumerate(c))))
    assert first == [1,17,1,9] and second == [16,10,20,4]
    assert (first[0]*second[1]-first[1]*second[0]) % 32 == 26
    assert not any((8-4*s+26*s**3)%32 == (8+12*s)%32 == 0 for s in range(0,32,2))
    print("logarithm columns modulo 32", first, second)


if __name__ == "__main__":
    quotient()
    klein()
    logs()
    print("PASS")
