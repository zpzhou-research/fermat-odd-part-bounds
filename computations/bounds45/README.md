# Computations 7.7 and 7.8

This directory contains the finite calculation for the first two bounds in Section 7 of the paper on the odd part of $z$. The inputs are exactly the four rows in the table in Section 7.3. No height bound, search budget or prior class number is an input. The calculation for $p=11$ through $w=4999$ is separate.

Use Python 3.10 or later without optimization. Run these commands in this directory.

## Check the published run

The [original archive](bounds45.zip) is the unmodified export of the 500 certified jobs in v11. Its SHA-256 is `20e50824852ff5fc107af93836b7a1e5e63e593eb98536749bfc9df70d3447ed`. The archive preserves the Windows command line, recorded timestamps and original digests. The checkers read ZIP members in place. They do not execute archived commands.

```sh
python -B check.py bounds45.zip
python -B crosscheck.py bounds45.zip
python -B quadratic_audit.py bounds45.zip
```

1. [check.py](check.py) compares the arithmetic sources with the v11 hashes, regenerates all GP requests, checks the input and result digests, reads each transcript and reconstructs the summary. It also accepts an extracted directory or an export from the standalone driver. Without an argument it checks only the grid.
2. [crosscheck.py](crosscheck.py) builds the four sets of triples directly from Section 7.3 without importing the driver. It solves the class equations in the recorded cyclic groups, checks the lists and the matrix of pair tests, and verifies the [counts](audit/tables.txt) in the paper. It also repeats the 323,904 congruence cases of Proposition 7.4 using the explicit polynomials for $F$ and $G$.
3. [quadratic_audit.py](quadratic_audit.py) uses reduced forms and continued fractions to check the class numbers of the 1,615 quadratic fields. It reconstructs the unit classes, the 5-torsion contribution and the alternatives above 2, then repeats the quadratic tests up to the number of classes entering each joint test. For the quintic fields it checks the discriminants only. All three commands use the Python standard library.

## Compare GP runs

Use GP 2.19.1 for the following reproducibility tests. Add `--gp "path/to/gp"` if needed. These commands start new GP processes and leave the original archive unchanged.

```sh
python -B replay.py --workers 2
python -B replay.py --all --local --workers 6
```

- The [first run](audit/sample.txt) repeats the unmodified GP calculation, including full certification in both fields, for 15 odd parts. They include all five surviving labels, both auxiliary primes above 499 needed for exclusions, and the endpoint 999. The comparison requires identical output lines apart from line endings.
- The [second run](audit/local.txt) rebuilds all fields and repeats the local arithmetic for the entire grid. For this check alone the program omits the quintic calls to `bnfcertify`. It keeps quadratic certification. Class group coordinates and unit indices may change with the generators. We compare discriminants, cyclic factors, ranks, torsion, counts for each ideal, stages, sizes of both lists and each matrix of obstruction primes up to permutations of rows and columns within that triple. This comparison relies on the original full certification for quintic fields.
- The JSON records for the [sample](audit/sample.json), [local tests](audit/local.json), [quadratic check](audit/quadratic.json) and [transcript check](audit/tables.json) give the commands from the repository root, input digests and results. The original GP seed is $220000+w$. A change of implementation may change representatives. The mathematical assertion in Computation 7.7 only requires inclusion of the surviving triples in the specified set.

Of the 500 jobs in the local comparison, 390 matched line for line after normalizing line endings. In the other 110 jobs, 1,116 rows differed in the lists of representatives or their indices while keeping the same ordered event matrix. A further 81 matrices agreed after row and column permutations. The comparison tests each triple separately. It makes no claim to identify a single change of basis for the whole field. The GP program always keeps the same pair of classes at all primes within a triple.

## Repeat all 500 jobs with full certification

Use command-line PARI/GP 2.19.1 or later on the executable search path. Append `--gp "path/to/gp"` if necessary.

```sh
python -B verify.py --workers 24 --resume
python -B check.py work/bounds45
```

The first command starts or resumes the 500 jobs. To limit dispatch to one hour, append `--seconds 3600`. Jobs already running can finish after that limit. The driver writes to `work/bounds45/`. An incomplete run establishes no conclusion for the grid. Use the same program versions and output directory to resume. For a new directory use `--out <parent>`. A completed run prints `COMPLETE bounds45 500 tasks`. Use the second command to check its records.

The original `bounds45.py`, `gp45.py` and `gp45.gp` are preserved byte for byte. The standalone `verify.py` schedules only this calculation. It uses a distinct manifest and cannot resume v11 checkpoints. A v11 run in progress must be resumed with its original driver. The file `v11.json` contains the old source and input digests for checking the original manifest. No other program or input from that distribution is needed here.

## What the rows mean

Each job treats one positive odd $w$ from 1 through 999. The sign is part of each label. For each $\rho$ use all $j$ in Lemma 7.1.

| Paper | v11 output | Range and signs | Cases |
|---|---|---|---:|
| 7.7 | 7.8 | All eight columns, both signs through 225 | 38,872 |
| 7.7 | 7.8 | $\rho=11$, positive 227–725 and negative 227–737 | 11,132 |
| 7.7 | 7.8 | $\rho=13$, both signs 227–999 | 17,028 |
| 7.8 | 7.9 | $\rho=11$, positive 727–737 | 132 |

The output key `7.5` refers to the elementary congruence calculation in the proof of Proposition 7.4. The old programs retain these historical labels to preserve the exact GP requests. The wider historical grid in `gp45.py` is restricted by `bounds45.grid` before any computation.

1. Stages 1 and 2 remove fifth powers and the remaining squares. For each field reached, `buildfield` requires `bnfcertify(B)==1`. The function `allclasses` solves the class equations for every allowed ideal, verifies generators, and multiplies by all relevant unit classes. In the quadratic field it omits the trivial fifth-power class.
2. Stages 3 and 4 use only the quadratic field. Stage 4 uses additional primes for the positive labels with $\rho=13$ and $w\ge727$.
3. Stage 5 uses the quintic field as well. The transcript lists the quadratic and quintic classes surviving the preliminary tests. For every pair it stores a prime giving an obstruction, or zero if the pair remains. An event of 5 denotes the test at 5. Survivors in the first three rows must have $(\rho,j)=(21,0)$ and signed odd part in $\{-31,13,17,33,113\}$. None may remain in the fourth row.

The tests used on a given row are necessary for retention as defined in Section 7.3. Omitting some tests can only enlarge the surviving set. At a good auxiliary prime where a chosen representative is not a unit, `allowed` replaces the ideal by a coprime one in its class and scales the representative by a fourth or fifth power. This gives the same test as any global representative that is a unit there.

## Reading the output

For a stage 5 entry, the data after the triple and stage are $m$, the list of $v$, the list of $u$, the obstruction matrix in row order and the list of surviving pairs. Each row corresponds to one $u$ and each column to one $v$. A zero denotes a surviving pair. An empty list of $u$ excludes the triple without any pair tests.

| Computation | Triples | Fifth powers | Further squares | Stage 3 | Stage 4 | Stage 5 | Pairs at stage 5 | Left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 7.7 | 67,032 | 100 | 823 | 54,902 | 22 | 11,185 | 26,199 | 5 |
| 7.8 | 132 | 0 | 11 | 74 | 0 | 47 | 161 | 0 |

For 7.7 the five pairs have labels $(s,21,0)$ for $s=-31,13,17,33,113$. Thus $a=0$ and $p\equiv1\pmod{20}$. Proposition 7.9 treats these values independently. For $m=17,33,113$, the records `ok/000008.json`, `ok/000016.json` and `ok/000056.json` give the quintic class groups $0$, $(\mathbb Z/5\mathbb Z)^2$ and $0$. Replacing the generator $\theta$ by $-\theta$ changes the sign of the radicand.

The fourth row (7.8) also lies in the extended calculation for $p=11$. The first two calculations and the extended one overlap and their counts must not be added to obtain a count of distinct triples.
