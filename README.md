# fermat-odd-part-bounds

Manuscript and computational supplement to Zhong-Peng Zhou, *Lower bounds for the odd part of z in the generalized Fermat equation x^r + y^s = z^p*.

[Paper (PDF, v14.11)](fermat-odd-part-bounds.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [Citation](CITATION.cff) · [Code license](LICENSE)

For a prime $p\ge11$, write $|z|=2^a w$ with $w$ positive and odd. Theorem 1.1 and Table 1 give the bounds for $(2,3,p)$, $(3,4,p)$, $(3,5,p)$, $(3,7,p)$ and $(4,5,p)$, including the ranges of $p$ and the exceptions.

For $(2,3,13)$, [Theorem 1.1 of the separate paper on $x^2+y^3=z^{13}$](https://github.com/zpzhou-io/fermat-2-3-13/blob/63fa0a5c1937e1906f94c4a8dd1a684d27aac8a6/paper/fermat-2-3-13.pdf) gives the full classification. It also rules out non-trivial primitive solutions for $(3,4,13)$ by applying the classification to $(y^2,x,z)$. The lower bounds and the computations here are independent of that result.

## Check the archived computations

Use Python 3.10 or later with assertions enabled. Only the standard library is needed. In a fresh copy of the repository, run these commands from the root directory before editing files or saving the notebook.

```sh
python -B run.py integrity
python -B run.py all
```

The first command compares the distributed files with [SHA256SUMS](SHA256SUMS). The second checks the archived results and repeats selected arithmetic. Its last line begins with `PASS records` on success. See the [expected output](computations/offline-checks.txt) for the intermediate checks.

These offline checks use the archived quintic computations. They do not start PARI/GP or reconstruct the Hecke operators. To repeat a calculation from its inputs, follow the relevant guide below.

## Guide to the computations

| Paper | File | Computation |
|---|---|---|
| Sections 2, 3, 5 and 6 | [Archive guide](computations/sections-2-6/README.md) | Locate the five original ZIP files, compare counts and check selected arithmetic. |
| Computations 7.7 and 7.8 | [Records and GP rerun](computations/bounds45/README.md) | Reconstruct all 67,032 and 132 triples, check the original GP output and repeat the quadratic sieve independently. |
| Lemma 7.1 and Computation 7.8 | [run.py](run.py) | Derive the 22 possible values of $j$ and locate the 132 cases of Computation 7.8 in the larger calculation. |
| Computation 7.11 | [7.11_odd_parts.ipynb](7.11_odd_parts.ipynb) | Follow the case $(-1007,11,34)$ through the two local exclusions, then check the records for all 110,000 triples. |
| Quadratic characters in Computation 7.11 | [short.py](computations/4511/verifier/short.py) | Check the principal relations and replay 12,796 short proofs. |
| Theorem 7.12 | [Section 7](paper/sections/s45.tex) | Apply the descent, including the perfect powers and the trivial fifth-power class, to deduce the bound. |

## Run individual checks

Use `python -B run.py <name>` from the repository root.

| Name | Scope |
|---|---|
| `archives` | Check the archived calculations for Sections 2, 3, 5 and 6 as described in the archive guide. |
| `bounds` | Check the 500 GP records, reconstruct the four rows independently, repeat the congruences in Proposition 7.4 and repeat the quadratic sieve. |
| `grid` | Match the extended grid at $p=11$ with all 110,000 cases, including the 132 cases of Computation 7.8. |
| `records` | Check the GP requests and transcripts of Computation 7.11 and replay the 12,796 short proofs. |

The additional command `python -B run.py plan` checks the initial grid and the perfect-power counts for Computations 7.7 and 7.8. The [500 original GP records](computations/bounds45/bounds45.zip) cover these two computations. For the separate calculation at $p=11$ through $w=4999$, see the [guide to Computation 7.11](computations/4511/README.md).

## Build the paper

Run the following commands in [paper/](paper/) with pdfLaTeX and BibTeX installed.

```sh
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

The local build produces `paper/main.pdf`. The [distributed PDF](fermat-odd-part-bounds.pdf) stays in the repository root. The source includes [main.bbl](paper/main.bbl) so readers can also compile with pdfLaTeX alone. Running BibTeX may change that tracked file on some TeX installations.

## Local power tests in Computation 7.11

The archived calculations use PARI/GP 2.19.1 for Computations 7.7 and 7.8. The following note concerns the separate GP 2.19.0 run in Computation 7.11.

In the two calls to `nfislocalpower` in [descent.gp](computations/4511/verifier/descent.gp) the elements are units at every prime above the tested rational prime $q$. Indeed, the integral ideal $I$ is prime to $210w$. In the quadratic field the only possible nontrivial ideal factor apart from $I^5$ is the quotient of the two primes over 2. In the quintic field the corresponding quotient is supported over 5 and occurs only for $5\nmid w$. Hence the denominator $d$ in an integral basis divides 2 or 5 respectively and is prime to every tested $q\mid w$. For a representative $A/d$, the integral representative $Ad^{k-1}$ differs by the $k$th power $d^k$. Both give the same local power test for $k=5$ or 4 respectively.

## Citation and license

Use [CITATION.cff](CITATION.cff) for the author, title and version of this release.

The [MIT License](LICENSE) applies to the author's Python and PARI/GP programs and the code cells in the notebook. Third-party material retains its original terms. The manuscript, its LaTeX source, the bibliography, the explanatory text and the recorded outputs are excluded from this grant.

Copyright © 2026 Zhong-Peng Zhou.
