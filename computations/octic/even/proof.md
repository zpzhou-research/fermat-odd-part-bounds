# Why the enumeration covers each field

Let $K$ be an octic number field of discriminant $D=-2^6 5^b7^c$.
We test the four pairs in $\{4,6\}\times\{5,7\}$ under the following local
hypotheses. The degrees in each tuple refer to the factors of
$K\otimes\mathbb Q_p$. At 5 and 7 each factor is totally ramified.

| Place | Allowed factors or degrees |
|---|---|
| 2 | $\mathbb Q_2(\sqrt[3]2)\times\mathbb Q_2(\sqrt[5]2)$ |
| 3 | Unramified, with degrees $(1,3,4),(8),(1,1,6)$ or $(1,2,5)$ |
| 5, $b=4$ | $(1,1,2,4)$ |
| 5, $b=6$ | $(1,7),(2,6)$ or $(1,2,5)$ |
| 7, $c=5$ | $(1,1,6)$ or $(1,2,5)$ |
| 7, $c=7$ | $(1,7)$ or $(8)$ |

See Appendix B of the accompanying paper for the origin of these
conditions when the algebra attached to $x^4+y^5=z^7$ is a field and $y$
is even. This enumeration addresses fields only. The possibility of a
product of a cubic and a quintic field is excluded in that appendix.

The two degrees at 2 already rule out a proper intermediate field $L$.
If $L$ has one place above 2, its degree divides both 3 and 5. If it
has two, each lies below exactly one place of $K$, so $[K:L]$ divides
both 3 and 5. These are the only possibilities, and in each case one
degree must be 1. Consequently every nonrational integer of $K$ generates it.

## A finite family of polynomials

Scale the complex coordinates of the Minkowski embedding by $\sqrt 2$.
The integer lattice then has covolume $\sqrt{|D|}$. Orthogonal projection
off the primitive vector $1$ of length $\sqrt8$ gives a rank-seven lattice
of covolume $\sqrt{|D|/8}$. By the classical Hermite constant
$\gamma_7^7=64$, some integer $\alpha$ with nonzero projection satisfies
$$
 H(\alpha)=\sum_{\sigma:K\hookrightarrow\mathbb C}
 |\sigma(\alpha)-\operatorname{Tr}(\alpha)/8|^2
 \le (8|D|)^{1/7}<S,\qquad
 S=\frac{1+\lfloor 10^4(8|D|)^{1/7}\rfloor}{10^4}.
$$
Integral translation and negation preserve $H$. Thus we may take
$t=-\operatorname{Tr}(\alpha)\in\{0,1,2,3,4\}$. Write
$$
 P(T)=\sum_{j=0}^8 a_j T^{8-j},\qquad
 F(T)=P(T-t/8)=\sum_{j=0}^8 d_j T^{8-j},
 \qquad a_0=d_0=1,\quad a_1=t,\quad d_1=0.
$$
Here $P$ is the minimal polynomial of $\alpha$. We can exclude $a_8=0$,
and for $t=0$ we may impose $a_3\ge0$ by negation.

The roots of $F$ sum to zero and the sum of their squared moduli is $H$.
Newton's identities give $2|d_2|\le S$ and $3|d_3|\le S^{3/2}$. The
arithmetic-geometric mean inequality gives $|d_8|\le(S/8)^4$. For $|T|^2=R$
the mean squared distance from $T$ to the roots is $R+H/8$. Applying
the same inequality to the product of these squared distances bounds
$|F(T)|^2$ by $(R+S/8)^8$. Averaging over the argument of $T$ gives
$$
 \sum_{j=0}^8 d_j^2 R^{8-j}\le (R+S/8)^8.
$$
For $k=2,\ldots,7$ choose $R=S(8-k)/(8k)$, which minimizes the resulting
upper bound on $d_k^2$. Take the best available bound on $|d_k|$, round
down and add one. The strict bounds $|d_j|<B_j$ are as follows.

| $(b,c)$ | $S$ | $B_2$ | $B_3$ | $B_4$ | $B_5$ | $B_6$ | $B_7$ | $B_8$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $(4,5)$ | 24.5523 | 13 | 41 | 151 | 233 | 275 | 229 | 89 |
| $(4,7)$ | 42.8103 | 22 | 94 | 459 | 935 | 1453 | 1601 | 821 |
| $(6,5)$ | 38.8864 | 20 | 81 | 379 | 735 | 1089 | 1143 | 559 |
| $(6,7)$ | 67.8038 | 34 | 187 | 1150 | 2949 | 5773 | 8001 | 5161 |

Given the preceding coefficients, $d_j=a_j+u$ with
$$
 8^j u=\sum_{i<j}8^i\binom{8-i}{j-i}(-t)^{j-i} a_i.
$$
Since $|u-\operatorname{trunc}(u)|<1$, every admissible integer $a_j$
satisfies $|a_j+\operatorname{trunc}(u)|\le B_j$. Both endpoints are included.
Here truncation is towards zero. Each extension of a prefix also has to
satisfy all six joint bounds. The code sums
$$
 \lfloor16|d_j|\rfloor^2
 \left\lfloor\frac{10^{10} R^{8-j}}{(R+S/8)^8}\right\rfloor
$$
over the known coefficients and rejects sums above $256\cdot10^{10}$.
Both floors and the omission of the remaining terms decrease the sum.

## Local tables and the discriminant

The characteristic polynomial of multiplication by $\alpha$ on $\mathcal O_K$
is $P$. On a product of local rings these polynomials multiply. This gives
three rules for generating all necessary residues.

* At 2 the Eisenstein roots give integral power bases. In each degree
  $n=3,5$, enumerate the $8^n$ coefficient vectors modulo 8. For a lift,
  the trace in the basis of $T^n-2$ is $n$ times its constant coefficient.
  Newton's identities therefore give the characteristic polynomial over
  the integers before reduction modulo 8.
* In an unramified component of degree $n$ at 3, an element of residue
  degree $d\mid n$ has characteristic polynomial $f^{n/d}$ modulo 3,
  with $f$ irreducible of degree $d$. Trial division by all monic
  polynomials through degree $\lfloor d/2\rfloor$ tests irreducibility.
* In a totally ramified component of degree $e$ at 5 or 7 the successive
  quotients in the uniformizer filtration modulo $p$ are one-dimensional.
  Multiplication acts on each by the same residue $u$. This gives $(T-u)^e$.

The numbers of distinct products at 2 and 3 are 58,656 and 3,288.
At 5 the two tables have 315 and 125 rows in increasing order of $b$.
At 7 the counts are 448 and 49 in increasing order of $c$. The prefix
trees keep all extensions occurring in each table. Testing the 840 residues
modulo $8\cdot3\cdot5\cdot7$ and stepping by 840 then enumerates exactly
the allowed extensions in the inclusive interval for $a_j$.

If $r$ is a repeated root modulo 3, at least two conjugates reduce to $r$.
Each difference from $r$ has valuation at least one by unramifiedness,
so $9\mid P(r)$. Also
$$
 \operatorname{Res}(P,P')=\operatorname{disc}P=D I^2,\qquad
 I=[\mathcal O_K:\mathbb Z[\alpha]].
$$
As $-7D$ is a square, the search requires $-7\operatorname{Res}(P,P')$
to be a square, including zero, modulo every prime from 11 through 131.
For polynomials $A,B$ of degrees $m,n$ and nonzero remainder $U$ of
degree $e$, the recursion uses
$\operatorname{Res}(A,B)=(-1)^{mn}\operatorname{lc}(B)^{m-e}\operatorname{Res}(B,U)$.
At a nonzero constant only the parity of its exponent affects the square class.

## One extra test for every prefix of length at least four

A prefix through $d_n$ determines the monic multiple of $F^{(8-n)}$.
Its coefficients are $d_j\binom nj/\binom8j$. We can therefore reject
a prefix whenever these coefficients contradict the bound on the roots.

For a monic polynomial of degree $l$ with roots $z_i$ summing to zero, put
$A=\operatorname{diag}(z_i)$ and $u=(1,\ldots,1)/\sqrt l$. The compression
of $A$ to $u^\perp$ has characteristic polynomial equal to the derivative
divided by $l$, by the cofactor formula
$u^*\operatorname{adj}(TI-A)u=l^{-1}\sum_i\prod_{j\ne i}(T-z_j)$.
Its squared Frobenius norm is
$\|A\|_F^2-\|Au\|^2-\|A^*u\|^2+|u^*Au|^2=(1-2/l)\sum_i|z_i|^2$.
Unitary triangularization bounds the sum of the squared eigenvalue moduli by
this norm squared. The new roots still sum to zero. Iteration bounds their
sum of squared moduli in degree $n$ by $n(n-1)S/56$.

Divide these roots by $\rho=\sqrt{S(n-1)/56}$. The resulting $w_i$ satisfy
$\sum|w_i|^2\le n$, so the coefficients $x_j$ of their monic polynomial
satisfy $|x_j|\le\binom nj$ by Maclaurin's inequalities applied to $|w_i|$.
Multiplication at $T$ and $-T$ yields the transformation
$$
 y_j=x_j^2+2\sum_{k=1}^{\min(j,n-j)}(-1)^k x_{j-k}x_{j+k},
$$
which replaces each root by its negative square. After successive rounds
the moduli are $|w_i|^{2m}$ with $m=1,2,4,8$. In each round the absolute
value of coefficient $j$ is at most
$$
 C_j(m)=\max_{\max(1,j)\le k\le n}\binom kj(n/k)^{mj}.
$$

Indeed, maximize $e_j(s_1^m,\ldots,s_n^m)$ over $s_i\ge0$ with
$\sum s_i=n$, choosing a maximizer with the fewest positive coordinates.
This suffices by monotonicity with $s_i=|w_i|^2$. Holding all but two
coordinates $a,b$ fixed, the expression is $A+B(a^m+b^m)+C(ab)^m$ with
$B,C\ge0$. For fixed $a+b$ it is convex in $ab$. To see this, expand
$a,b=((a+b)\pm\sqrt{(a+b)^2-4ab})/2$. Odd powers of the radical cancel,
leaving a nonnegative combination of powers of the nonnegative affine
function $(a+b)^2-4ab$. Unequal positive $a,b$ would give an interior
maximum, forcing the endpoint $ab=0$ to be a maximum too. This contradicts
the choice of maximizer. Hence its $k$ positive coordinates all equal $n/k$.

## Exact final checks

[finish.py](../next/finish.py) computes the determinant of the trace matrix
of $1,\alpha,\ldots,\alpha^7$ by fraction-free elimination, checking each
division. It requires $\operatorname{disc}P/D$ to be a positive integer
square and takes its integer square root $I$. A root between $-12$ and
$12$ or a verified monic cubic divisor rules out irreducibility. The search
for a cubic uses coefficient ranges $[-10,10],[-24,24],[-50,50]$ in
descending order, followed by exact polynomial division. Failure to find
such a divisor never excludes a polynomial.

For each residue $u$ at a totally ramified place, take the negative sides
of the Newton polygon of $P(T+u)$. A side of width $n$ and drop $r$
accounts for $n$ roots with valuation $r/n$. Every local factor of degree
$e$ has all its roots on one side and requires $er/n$ integral. The program
tries all assignments of the allowed degrees to sides, filling each width
and using all eight roots. At the unramified prime 3 each slope must be
integral.

For every prime $q\mid I$ with $q\nmid D$, the algebra $\mathcal O_K/q$
is reduced. The code tries integer lifts of $h=T^{q^m}-T$ reduced modulo
$(q,P)$ and verifies $h^8=0$ in that quotient before using a lift.
It follows that $h(\alpha)\in q\mathcal O_K$, so
$q^j\mid\operatorname{Tr}(h(\alpha)^j)$ for $1\le j\le8$.
The traces are computed in $\mathbb Z[T]/(P)$. A failed witness search
causes no rejection.

Finally the index valuation can sometimes be computed exactly at 2, 5 or 7.
For each residue, try lifts $u$ modulo $p^2$ until all its negative sides
have $\gcd(n,r)=1$. These lifts select the same cluster of roots modulo $p$.
Skip the test at this prime unless every cluster succeeds and the widths
sum to eight. Each such side forces one totally ramified factor, since
the denominator of the valuation of a translated root $w$ is $n$.
The elements
$$
 w^j/p^{\lfloor jr/n\rfloor},\qquad 0\le j<n,
$$
form an integral basis. Their valuations are distinct in $[0,1)$, so a
linear combination over $\mathbb Q_p$ is integral exactly when all its
coefficients are integral. This gives an index valuation $(n-1)(r-1)/2$
for the factor. The discriminant of a product also includes the squared
pairwise resultants. Different residues give units. At the same residue,
sides $(n,r)$ and $(m,s)$ have distinct slopes, so each root difference
has valuation $\min(r/n,s/m)$ and the resultant contributes $\min(mr,ns)$
to the index valuation. The sum must equal $v_p(I)$.

Any polynomial that survives all tests is reported as unresolved.
An empty final list at the full bound for every trace label therefore
excludes the field with the specified discriminant and local conditions.

## Rounding and integer sizes

The two Python input modules use integers, rational numbers and integer
roots. To obtain $x_j=d_j\lambda_j$, with
$\lambda_j=\binom nj\rho^{-j}/\binom8j$, the C++ code multiplies $8^jd_j$
by $\lfloor 2^{51}\lambda_j\rfloor$ and divides by $2^{3j+16}$ towards zero.
The result has 35 fractional bits and absolute error at most
$E_j=2^{-35}+10000\cdot2^{-51}$. Suppose the current exact coefficients
have bounds $C_j$ and errors at most $E_j$. The next convolution is summed
exactly before truncation to $s$ fractional bits. Summing the product
errors over ordered pairs gives
$$
 E'_j=2^{-s}+\sum_{i+k=2j}E_i(2C_k+E_k).
$$
The first three rounds use $s=35$ and the fourth uses $s=25$.
Rejection requires a stored absolute value above
$\lfloor2^s(C_j(m)+E'_j)\rfloor+1$. No floating-point calculation controls
a search bound or a rejection.

* In either translation the coefficient magnification is at most
  $\max_j\sum_{i\le j}\binom{8-i}{j-i}2^{i-j}=16.25$.
  At a trial extension $|d_j|<B_j+1<10000$, so $|a_j|<2\cdot10^5$.
  Even after multiplication by 16, the absolute sums in the scaled
  translation are bounded by $16\cdot8^8\cdot17\cdot2\cdot10^5<2^{63}$.
  The joint weights are at most $10^{10}$, the retained budgets at most
  $256\cdot10^{10}$, and the deductions use signed 128-bit arithmetic.
* Here $\rho>1$, so the starting product is bounded by
  $10000\cdot8^8\cdot2^{51}$. Initial fixed-point values and subsequent
  thresholds are checked to be below $2^{60}$ in magnitude. At most nine
  ordered products sum to less than $9\cdot2^{120}<2^{127}$ in magnitude.
  The four residue masks occupy disjoint bit positions starting at
  0, 16, 19 and 24, all below bit 31. Modular products are at most $131^2$.
* For each fixed trace and each of the first three cases, every prefix
  agrees with at least one full row modulo 7. Thus all levels are bounded
  by $448\prod_{j=2}^8(1+\lfloor2B_j/7\rfloor)$, at most
  $134\,114\,339\,260\,661\,760$. Even five times this fits in a signed
  64-bit counter. For $(6,6,7)$ the form $(T-u)(T^7-v)$ modulo 7 fixes
  $a_2,\ldots,a_6$ and determines $a_8$ given $t,a_7$. With $h_7=1$ and
  $h_j=7$ otherwise, each process handles one trace and has at most
  $\prod_{j=2}^8(1+\lfloor2B_j/h_j\rfloor)=5\,833\,035\,266\,283\,225\,000<2^{63}$
  nodes at any level. Batch totals are combined using Python integers.
