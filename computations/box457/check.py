"""Check the stored (4,5,7) calculation. Only --full enumerates the whole box."""

import argparse
from fractions import Fraction
from itertools import product
from math import factorial, gcd, isqrt
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
Y, Z = 60_000_000_000, 50_000_000
LOCAL = (2, 11, 31)
SIEVE = (17, 41, 73, 89, 97, 113, 137, 193, 233)
m = 2 * 11 * 31
M = m**4
PREFIX = 3 * m


def lift_roots(u, p):
    """Solve v^5 = u^7 modulo p^4 one digit at a time."""
    roots = [v for v in range(1, p) if (v**5 - u**7) % p == 0]
    for j in range(1, 4):
        lifts = (v + k * p**j for v in roots for k in range(p))
        roots = [w for w in lifts if (w**5 - u**7) % p**(j + 1) == 0]
    return roots


def prefix_pairs():
    """Enumerate all small u without preselecting residue classes for u."""
    for u in range(1, PREFIX + 1):
        if gcd(u, m) != 1:
            continue
        choices = [lift_roots(u, p) for p in LOCAL]
        for residues in product(*choices):
            v, modulus = 0, 1
            for p, a in zip(LOCAL, residues):
                # Solve v + modulus * k = a mod p^4.
                k = (a - v) * pow(modulus, -1, p**4) % p**4
                v += modulus * k
                modulus *= p**4
            if v > M // 2:
                v -= M
            if abs(v) <= Y:
                yield u, v


def verify_records(lines):
    tag, *totals = lines[-1].split()
    # The units that are fifth powers have orders dividing 2 and 6.
    classes = [r for r in range(1, m + 1)
               if r % 2 and pow(r, 2, 11) == pow(r, 6, 31) == 1]
    projected = sum((Z - r) // m + 1 for r in classes)
    counts = [len(classes), projected, 12_199_394, 88]
    assert tag == "totals" and list(map(int, totals)) == counts, totals
    assert counts[:2] == [12, 879_765] and M > 2 * Y
    print("Recorded classes, positive u, pairs, survivors:", *counts)

    groups = {"sample": set(), "check": set()}
    for row in lines[:-1]:
        name, first, second = row.split()
        u, v = int(first), int(second)
        assert 1 <= u <= Z and 0 < abs(v) <= Y and gcd(u * v, m) == 1, row
        assert (u**7 - v**5) % M == 0 and (u, v) not in groups[name], row
        groups[name].add((u, v))

    sample, final = groups["sample"], groups["check"]
    assert sample == set(prefix_pairs()) and len(sample) == 491
    assert len(final) == counts[-1]
    print(f"Independent lift through u = {PREFIX}:", len(sample), "pairs")

    # In every chosen field the fourth powers are closed under negation.
    # This lets us check both signs of z with the same membership test.
    for q in SIEVE:
        assert q % 8 == 1 and all(q % d for d in range(2, isqrt(q) + 1)), q
        fourth = {pow(r, 4, q) for r in range(q)}
        assert 0 in fourth and fourth == {-a % q for a in fourth}, q
        for u, v in final:
            assert (u**7 - v**5) % q in fourth, (u, v, q)
        sample = {(u, v) for u, v in sample if (u**7 - v**5) % q in fourth}
    assert sample == {(u, v) for u, v in final if u <= PREFIX}
    return final


def verify_last_step(pairs):
    retained = {(u, v) for u, v in pairs
                if u * v % 3 and (u**7 - v**5) % 81 == 0}
    parameters = (1, 5, 7, 13, 17, 19, 23, 25, 29)
    assert retained == {(t**5, t**7) for t in parameters}, sorted(retained)
    assert all(u**7 == v**5 for u, v in retained)
    print("After the conditions at 3, all differences vanish. Values of t:", *parameters)

    # Cross-check all 88 pairs, even those discarded at 3, over the integers.
    zeros = 0
    for u, v in pairs:
        d = u**7 - v**5
        if d == 0:
            zeros += 1
            continue
        x = isqrt(isqrt(abs(d)))
        assert x**4 < abs(d) < (x + 1)**4, (u, v, d, x)
    assert zeros == 14
    print(f"Direct check: {zeros} zero differences, {len(pairs) - zeros} nonzero, "
          "none a signed nonzero fourth power.")


def verify_height():
    # From 1/5! onwards, consecutive terms of the series for e have ratio <= 1/6.
    partial = sum(Fraction(1, factorial(j)) for j in range(5))
    assert partial + Fraction(6, 5 * factorial(5)) < Fraction(68, 25)
    assert 68**124 < 25**124 * Y**5 < 25**124 * Z**7


def enumerate_box():
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "reduce"
        subprocess.run(["g++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(HERE / "reduce.cpp"), "-o", str(exe)], check=True)
        return subprocess.check_output([str(exe)], text=True).splitlines()


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled (no -O).")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true",
                        help="compile reduce.cpp and regenerate every record")
    args = parser.parse_args()
    lines = (HERE / "records.txt").read_text(encoding="ascii").splitlines()
    if args.full:
        print("Recomputing all pairs in the rectangle.", flush=True)
        fresh = enumerate_box()
        assert fresh == lines, "Recomputed records differ from records.txt."
        print("Every recomputed line matches records.txt.")
    else:
        print("Checking saved records and the small prefix only.")
    verify_last_step(verify_records(lines))
    verify_height()
    print("Exact height comparison passed.")


if __name__ == "__main__":
    main()
