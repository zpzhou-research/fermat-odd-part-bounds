"""Check the cubic root-pair calculation in F_27, using only Python integers."""

if not __debug__:
    raise SystemExit("Run without -O.")


# Triples represent u + v*a + w*a^2, where psi(a) = a^3 - a^2 - a - 1 = 0.
ONE = (1, 0, 0)
A = (0, 1, 0)
assert all((x**3 - x**2 - x - 1) % 3 for x in range(3))


def add(*terms):
    return tuple(sum(row) % 3 for row in zip(*terms))


def scale(k, u):
    return tuple(k*x % 3 for x in u)


def mul(*terms):
    result = ONE
    for u in terms:
        c = [0]*5
        for i, x in enumerate(result):
            for j, y in enumerate(u):
                c[i+j] += x*y
        for k in (4, 3):
            for j in (1, 2, 3):
                c[k-j] += c[k]  # a^3 = a^2 + a + 1
        result = tuple(x % 3 for x in c[:3])
    return result


def power(u, n):
    return mul(*([u]*n))


def divide(u, v):
    assert v != (0, 0, 0)
    return mul(u, power(v, 25))


def poly(coefficients, x):
    value = (0, 0, 0)
    for c in coefficients:
        value = add(mul(value, x), scale(c, ONE))
    return value


def lift_derivative(x):
    # Differentiate 4*T^5*psi(T) = eta*(4*T - 1) at eta = 0.
    assert poly([25, 20, 14, 14], x) == (0, 0, 0)
    dpsi = poly([75, 40, 14], x)
    return divide(poly([4, -1], x), scale(4, mul(power(x, 5), dpsi)))


def g(x):
    return poly([10, 4, 2, 2, -1], x)


def dg(x):
    return poly([40, 12, 4, 2], x)


s, t = power(A, 3), power(A, 9)
ds, dt = lift_derivative(s), lift_derivative(t)
for x in (A, s, t):
    assert lift_derivative(x) == add(ONE, scale(-1, x))

# At eta = 0, differentiating P = g(s)*g(t)/(1-eta) contributes +P.
p = mul(g(s), g(t))
dp = add(mul(dg(s), ds, g(t)), mul(g(s), dg(t), dt), p)
den = add(p, scale(-1, ONE))
w = divide(add(scale(2, ONE), scale(-4, add(s, t)), scale(-2, p)), den)
dw = divide(add(scale(-4, add(ds, dt)), scale(-2, dp), scale(-1, mul(w, dp))), den)
b = poly([5, 28, 70, 70], w)
d = divide(add(b, divide(scale(-70, ONE), p)), w)
coefficient = divide(dw, d)

assert add(s, t) == (1, 2, 0) and add(ds, dt) == (1, 1, 0)
assert p == (0, 1, 2) and dp == (0, 2, 1)
assert w == (1, 1, 0) and dw == (1, 1, 1) and d == (1, 0, 2)
assert coefficient == (0, 1, 1)
assert add(coefficient, power(coefficient, 3), power(coefficient, 9)) == ONE
print("PASS cubic root pair: W'/D = a^2 + a, trace = 1 in F_3.")
