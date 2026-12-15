"""The t > 1 congruence tests. The paper supplies the t = 1 argument."""
from functools import lru_cache
import math

from .arithmetic import primes, require


@lru_cache(None)
def targets(m, h):
    square = {x * x % m for x in range(m)}
    return {(5*r**4 + 10*h*r*r + h*h) % m for r in range(m)
            if (r*(r**4 + 10*h*r*r + 5*h*h)) % m in square}


def trivial(bound):
    """The t>1 congruence check. The t=1 argument and the reduction are analytic inputs."""
    mods = (32, 3, 7, 11, 13, 17, 25, 31, 41, 61, 241)
    require(all((pow(2, 2640, m) == 1 for m in mods[1:])) and pow(2, 11, 32) == 0, 'period')
    count = 0
    for t in range(3, math.isqrt(bound) + 1, 2):
        if any(t % q == 0 and q % 5 not in (1, 4) for q in primes(t)):
            continue
        for D in range(1, bound // (t*t) + 1, 2):
            if math.gcd(D, t) != 1:
                continue
            c = math.gcd(D, 5)
            for eps, sig in ((1, 1), (-1, 1), (-1, -1)):
                active = set(range(241))
                count += 241
                for m in mods:
                    if c == 5 and m == 25:
                        continue
                    F = sig * c * pow(t, 11, m) % m
                    h = eps * pow(D, 11, m) * pow(c, -2, m) % m
                    active = {a for a in active if F in targets(m, h * pow(2, 11 * a, m) % m)}
                    if not active:
                        break
                require(not active, f'trivial fifth class unresolved t={t}, D={D}')
    return count
