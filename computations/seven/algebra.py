"""Optional symbolic verification of Appendix B, using SymPy."""
from sympy import QQ, discriminant, expand, cancel, symbols

if not __debug__:
    raise SystemExit("Run this check without -O.")

x, t, r, u, w = symbols("x t r u w")
g = 10*x**4 + 4*x**3 + 2*x**2 + 2*x - 1
psi = 25*x**3 + 20*x**2 + 14*x + 14
f = 4*x**5*psi - t*(4*x-1)
assert not expand(f - g**2 + (1-t)*(1-4*x))
assert discriminant(f, x) == expand(-2**28 * 5**12 * 7**7 * t**4 * (t-1)**4)
assert expand((4*x-1)*f.diff(x) - 4*f - 280*x**4*g) == 0
assert g.subs(x, QQ(1, 4)) == -QQ(35, 128)
print("Fibre and discriminant checked.")


def H(z):
    return 128*g.subs(x, (1-z)/4)


A = 5*w**3 + 35*w**2 + 70*w + 35
B = 5*w**3 + 28*w**2 + 70*w + 70
C = 5*w**2 + 28*w + 70
assert expand(B**2 - 140*A - w**2*(C**2-980)) == 0
assert expand(5*C - 154 - (5*w+14)**2) == 0
P = r*u
identity = (A*P**2-B*P+35).subs(w,(r-u)**2/(P-1))
assert cancel(u*H(r*r)-r*H(u*u)-(r-u)*(P-1)**2*identity) == 0

# U = 5(C + D)/2, with D^2 = C^2 - 980. Verify U + 6125/U = 5C
# and the differential after eliminating D' via DD' = CC'.
d = symbols("d")
U = 5*(C+d)/2
assert expand(U**2 - 5*C*U + 6125 - 25*(d**2-C**2+980)/4) == 0
assert expand(5*(d+C)*C.diff(w)/2 - 2*U*(5*w+14)) == 0
print("PASS root-pair map and differential.")
