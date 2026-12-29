# The reducible case of (3,7,p)

Run from the repository root with Python 3.10 or later and assertions enabled. The program uses only the standard library.

```sh
python -B computations/ray37.py
```

Section 7 proves that for each auxiliary prime $q$ with $q\ne p$ and $q\nmid z$, reducibility forces $T\equiv 1+q\pmod{p\mathcal O_K}$ for one of the displayed character sums. Here $K=\mathbb Q(\zeta_7+\zeta_7^{-1})$. The program verifies the unit calculations used in that argument and the finite test below.

Choose a generator $g$ of $\mathbb F_q^\times$ and set $\eta(g)=\zeta_{21}$. We evaluate the ordinary trace formula for $q-2$ ordinary parameters $t\ne0,1$. The two cases $q\mid y$ and $q\mid x$ give seven and three more parameters, respectively, since only the class of $t_0$ modulo seventh or third powers matters. We keep every parameter, even when the separate conditions on the residue of $z$ would exclude it.

The program reduces each sum modulo $\Phi_{21}$ in the integral power basis of $F=\mathbb Q(\zeta_{21})$ and checks invariance under the powers $-1$ and $8$ fixing $K$. Since $p\mathcal O_F\cap K=p\mathcal O_K$, the required congruence holds exactly when $p$ divides all twelve coefficients of $T-(1+q)$. For each $q$ we take the prime divisors at least 11 of the coefficient gcds and include $p=q$ separately.

| $q$ | Parameters | Exceptional primes including $q$ |
|---:|---:|---|
| 211 | 219 | 211 |
| 337 | 345 | 11, 337 |
| 379 | 387 | 379 |
| 463 | 471 | 13, 463 |
| 673 | 681 | 23, 179, 223, 673 |

The exceptional sets are pairwise disjoint, so at least four of these primes divide $w/3^{v_3(w)}$. Their smallest possible product is $211\cdot337\cdot379\cdot463=12,477,643,039$. The final lines should be

```text
PASS: 2103 parameters. Pairwise disjoint exceptional sets.
At least four primes divide w/3^v_3(w). Minimum product 12477643039.
```

The older ray class computations in [proof-37.zip](sections-2-6/proof-37.zip) remain available for comparison. This verification is independent of those records. The absolutely irreducible case uses separate Hecke computations.
