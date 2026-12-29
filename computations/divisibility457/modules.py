"""Exact computations on orbit functions. All spaces use column vectors."""

import numpy as np
from fractions import Fraction
from algebra import Space

SPLIT = {
    11: ((3, 1), (4, -1)),
    19: ((4, 1), (5, -1)),
    31: ((5, 2), (7, -2)),
    59: ((7, 2), (9, -2)),
}


def rank0(A):
    # Row elimination over the rationals, indexed by the last nonzero column.
    basis = {}
    for row in A.tolist():
        v = list(map(Fraction, row))
        while any(v):
            j = max(i for i, t in enumerate(v) if t)
            if j not in basis:
                basis[j] = [t / v[j] for t in v]
                break
            v = [t - v[j] * b for t, b in zip(v, basis[j])]
    return len(basis)


def check_z():
    S = Space(2)
    R = np.vstack([S.trace, S.trace[:, S.reverse]])
    I = np.eye(13, dtype=np.int32)
    X, Y = [I[S.hecke(pi)].sum(axis=0) for pi in SPLIT[11]]
    assert np.array_equal(X @ Y, Y @ X)
    checks = [R, np.vstack([R, X - Y]), np.vstack([R, X @ X + X - 6 * I])]
    ranks = list(map(rank0, checks))
    print("even z: three ranks over Q", ranks)
    assert ranks == [5] * 3


def kernel(A):
    """Gauss-Jordan over F7 using all rows, pivoting from the right."""
    rows, n = A.shape
    G = (A % 7).astype(np.uint8)
    piv, free = [], []
    scales = np.arange(7, dtype=np.uint8)
    for j in reversed(range(n)):
        i = len(piv)
        nz = np.flatnonzero(G[i:, j])
        if not len(nz):
            free.append(j)
            continue
        piv.append(j)
        k = nz[-1] + i
        G[[k, i]] = G[[i, k]]
        G[i] = (G[i] * pow(int(G[i, j]), -1, 7)) % 7
        factors = G[:, j].copy()
        factors[i] = 0
        where = np.flatnonzero(factors)
        plus = (7 - scales[:, None]) * G[i] % 7
        block = G[where] + plus[factors[where]]
        G[where] = block - (block >= 7).astype(np.uint8) * 7
    assert not np.any(G[len(piv) :])
    assert np.array_equal(G[: len(piv), piv], np.eye(len(piv), dtype=np.uint8))
    X = np.zeros((n, len(free)), dtype=np.int32)
    X[free] = np.eye(len(free), dtype=np.int32)
    X[piv] = (-G[: len(piv), free].astype(np.int32)) % 7
    return X, np.array(free, dtype=np.int64)


def dyadic(S):
    w = S.reverse
    ix, collapse = np.unique(np.minimum(w, np.arange(S.dim)), return_inverse=True)
    # A W-invariant vector is determined by its values on ix.
    assert np.all((S.trace == 0) | (S.trace == 1))
    assert np.all(S.trace.sum(axis=1) == 4)
    i, j = S.trace.nonzero()
    R = np.zeros((len(S.trace), len(ix)), dtype=np.int32)
    np.add.at(R, (i, collapse[j]), S.trace[i, j])
    B, F = kernel(R)
    full = B[collapse]
    assert np.array_equal(full[w], full)
    assert not np.any(sum(full[g] for g in j.reshape(len(R), 4).T) % 7)
    print("W2=+1 dimension, after trace", len(ix), len(F))
    return full, ix[F]


def apply(H, X):
    Y = np.zeros_like(X, dtype=np.int32)
    for row in H:
        Y += X[row]
    return Y % 7


def step(blocks, op, possible):
    refined = {}
    for key, (X, F) in blocks.items():
        Y = op(X)
        restricted = Y[F]
        # Any eigenvector solves the equations on F, even if nonsemisimple.
        for v in possible(key):
            K = restricted.copy()
            K[np.diag_indices(len(K))] -= v
            coeff, free = kernel(K)
            if not len(free):
                continue
            # When the free coordinates are fixed the coefficients are unique.
            Z = (X @ coeff) % 7
            assert np.array_equal(op(Z), Z * v % 7)
            assert np.array_equal(Z[F[free]], np.eye(len(free), dtype=np.int32))
            refined[key + (v,)] = Z, F[free]
    return refined


def check_x(records):
    S = Space(32)
    blocks = {(): dyadic(S)}
    for q in (3, 11, 13, 19, 59):
        allowed = records[q]
        if q not in SPLIT:
            H = S.hecke((q, 0))
            blocks = step(
                blocks, lambda X: apply(H, X), lambda key: sorted(a for a, in allowed)
            )
        else:
            A, B = [S.hecke(pi) for pi in SPLIT[q]]
            blocks = step(
                blocks,
                lambda X: (apply(A, X) + apply(B, X)) % 7,
                lambda key: sorted({a for a, b in allowed}),
            )
            blocks = step(
                blocks,
                lambda X: apply(B, apply(A, X)),
                lambda key: sorted({b for a, b in allowed if a == key[-1]}),
            )
        print(
            "q",
            q,
            "spaces",
            len(blocks),
            "dimension",
            sum(len(F) for X, F in blocks.values()),
        )
    ((key, (X, F)),) = blocks.items()
    assert key == (3, 0, 0, 0, 0, 0, 0, 0) and len(F) == 4
    for q in (11, 31):
        A, B = [S.hecke(pi) for pi in SPLIT[q]]
        assert not np.any((apply(A, X) + apply(B, X)) % 7)
        assert not np.any(apply(A, apply(B, X)))
        assert not np.any(apply(B, apply(A, X)))
        print("zero sum and product on all four columns at", q)
