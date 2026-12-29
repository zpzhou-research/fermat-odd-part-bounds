# Section 8. Disjoint grids and reduction at 311

Run these commands in this directory. The first uses Python 3.10 or later with the standard library. The second uses PARI/GP and has been tested with version 2.19.1.

```sh
python -B check.py
gp -fq reduce311.gp </dev/null
```

Expected output is in [check.log](check.log) and [reduce311.log](reduce311.log).

## The signed triples

At a fixed representative $\rho$, the least prime $p_0$ of its column in (8.2) suffices to generate $\mathcal J_\rho$. The choices $a=0,1$ give all possible values below 20. The choices $2\le a\le21$ run through an entire period above that threshold. Each row includes both signs and all positive odd $w$ in its interval.

| Computation | Range | Source of labels | Triples |
|---|---|---|---:|
| 8.7 | $w\le225$, all columns except 11 | [bounds45](../bounds45/README.md) | 33,900 |
| 8.7 | $227\le w\le999$, column 13 | bounds45 | 17,028 |
| 8.8 | $w\le4999$, column 11 | [4511](../4511/README.md) | 110,000 |

The [four rows in the bounds45 archive](../bounds45/README.md#what-the-rows-mean) contain 67,164 triples. To obtain the first two rows of the table above, remove the column with $\rho=11$. Its 16,236 triples comprise 4,972 from archive row 1, 11,132 from row 2 and 132 from row 4. Together they cover both signs and all 22 values of $j$ for the 369 odd parts through 737. All of them occur in the last row of the table above.

Thus Computation 8.7 uses $67\,164-16\,236=50\,928$ triples. Computation 8.8 uses all 110,000 triples in column 11, for a total of 160,928 distinct triples.

[check.py](check.py) reads every recorded signed label from the three input archives, includes the short witnesses from the nested archive, rejects duplicate labels within either computation and compares the sets with the table. It also checks the perfect powers and recounts the stages and pair outcomes from the transcripts. In the first two rows exactly five pairs remain after the recorded tests. The paper needs only the inclusion of all retained triples in the indicated five-element set.

The comparison concerns $(\epsilon w,\rho,j)$ and the necessary local tests. For primes $p>11$ with $p\equiv11\pmod{20}$, Lemma 8.1 gives the same column as for $p=11$, with $j=11$ omitted. Section 8.1 and Proposition 8.4 use [extra45.py](../extra45.py) to treat squares and the trivial fifth-power class through $w=4999$. The only remaining square would have $w=1521$ and $p\equiv3\pmod5$, outside all three rows. Thus Section 8.3 gives the implication from a solution to retention throughout the table, for the entire residue classes of the exponents.

## Arithmetic checks

The grid check reads records. For checks of the class equations, quadratic sieve, congruences and short proofs, run the following from this directory.

```sh
python3 -B ../../run.py bounds
python3 -B ../../run.py records
```

To regenerate the six complete GP jobs containing the five surviving labels and the one obstruction above 499 in the first two rows, use the following command with GP 2.19.1 on the path.

```sh
(cd ../bounds45 && python -B replay.py --workers 2 --odd 13 17 31 33 113 539)
```

The six jobs reproduced all 1,808 rows, 28 quadratic field records and 30 quintic field records, with full certification in both fields. Comparisons ignore line endings. Both archive guides distinguish arithmetic replay from comparison of recorded transcripts and describe the full certification inputs. The checks above rely on recorded GP results for the remaining quintic fields.

## The last step of Proposition 8.9

[reduce311.gp](reduce311.gp) counts points on $V^2=X^5+33$ over the two fields of orders $311$ and $311^2$. In the quadratic extension with $i^2=-1$, the quadratic character of $a+bi$ equals the Legendre symbol of $a^2+b^2$. For each of the 270 affine points over the prime field, the program adds its divisor class to zero 701 times by addition of reduced divisors. At each step it checks monicity, the degree bound on the second polynomial, and divisibility by the first. In every case the final first polynomial has degree two. The rank and divisibility arguments preceding this finite calculation are in the paper.

### The linear system and a second check

Run the following command here, or use the top-level offline checks.

~~~sh
python -B check311.py
~~~

[check311.py](check311.py) enumerates squares over the quadratic extensions for the two point counts. It checks the 27 matrices of Proposition 8.9 by ordinary elimination modulo 311. For a slightly stronger check the same program uses polynomial division to verify the final degrees in the GP record. To test the multiples, suppose the negative of $701D(Q)$ is $D(R)$, allowing $R=\infty$. A function with divisor $701Q+R-702\infty$ then has the form $A(X)-B(X)V$ with $\deg A\le351$ and $\deg B\le348$, since $X,V$ have pole orders 2 and 5 at infinity. It must vanish to order at least 701 at $Q=(s,t)$.

All 270 points have $st\ne0$. In the coordinate $T=X/s-1$ put $W=V/t$ and $M=T^{701}$. After rescaling the polynomials, the vanishing condition reads $A=EM+Bw$ for some polynomial $E$, where $w$ is the expansion of $W$ modulo $M$ with constant term one. The identity
$$
W^2=1+\frac{s^5}{s^5+33}\big((1+T)^5-1\big)
$$
determines each successive coefficient by division by two. Only 27 distinct values of $s^5$ occur.

For every value the Euclidean algorithm on $M,w$ reaches a remainder $r=CM+Dw$ of degree 352. Its coefficient $D$ has degree 701 minus the degree of the preceding remainder, so $\deg D\le348$. This follows inductively by adding the degree of each successive quotient, starting at $D=1$ for $w$. The two coefficients $C,D$ are coprime because the row operations are invertible. Now $AD\equiv Br\bmod M$ gives equality since both degrees are at most 700. Thus $ED=BC$, so $D$ divides $B$ and $r$ divides $A$. The degree of $A$ forces $A=B=0$, a contradiction. This verifies independently that all 270 reduced multiples have degree two.

### The addition used by the GP cross-check

Put $F(X)=X^5+33$.
Represent a divisor class by a pair $(a,b)$ with $a$ monic, $\deg b<\deg a\le2$ and $a\mid F-b^2$.
This denotes the divisor cut out by $a(X)=0$, $V=b(X)$, minus $(\deg a)\infty$.

Starting at $(1,0)$, add $D(Q)$ successively $701$ times.
If $a(s)=0$ and $b(s)=-t$, cancel the conjugate pair by dividing $a$ by $X-s$ and reducing $b$ modulo the new $a$.
Otherwise set
$$
 A=a(X)(X-s),\qquad B=b+c a,\qquad
 c=\begin{cases}
 (t-b(s))/a(s)&a(s)\ne0,\\
 ((F-b^2)/a)(s)/(2t)&a(s)=0.
 \end{cases}
$$
In the second case $b(s)=t\ne0$.
The choice gives $B(s)=t$ and $A\mid F-B^2$, so $(A,B)$ represents the sum, including when the point occurs with multiplicity.
If $\deg A\le2$ keep this pair.
Otherwise $V-B(X)$ has a pole of order five at infinity, and the two residual intersections give the negative of the sum.
Thus replace the pair by
$$
 a=(F-B^2)/A,\qquad b=-B\bmod a.
$$
