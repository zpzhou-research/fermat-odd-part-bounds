# Verification records for Computation 8.8

Computation 8.8 checks all 110,000 triples $(\epsilon w,11,j)$ in the
$\rho=11$ column of (8.2). For $x^4+y^5=z^{11}$, write $z=\epsilon 2^a w$
with $w$ positive and odd. The calculation covers both signs, every
$a\ge0$ and $1\le w\le4999$, without a height estimate. By Lemma 8.1
the same column covers every prime $p\equiv11\pmod{20}$, with $j=11$
omitted when $p>11$.

## Check the files offline

Use Python 3.10 or later. From this directory, run

```sh
python -B offline.py
```

The final line starts with `OFFLINE_RECORDS_PASS` on success.
A [separate run with GP 2.19.1](../../replay4511/all.txt) reproduced the local
tests for all 2,500 odd parts, using the archived quintic class number bounds.
The check uses only the standard library. The data archives contain the
mathematical records, with executable paths and run identifiers omitted.
The common GP program is recorded once. Each call was reconstructed and
checked against the original job before the records were repackaged.

The script reconstructs the signed labels, checks the class-number
transcripts, replays the 12,796 short witnesses and checks the small
congruences. It regenerates each GP request, compares it with the archived text, checks the coverage of the labels and compares the counts with
the archived report. The short witnesses use the routines in
`verifier/arithmetic.py` and `verifier/short.py`.

## Read the records

- `inputs/handoff.zip` contains the initial classification, short witnesses,
  auxiliary primes and 3,930 original class-number transcripts.
- `inputs/previous.json` contains 49 further transcripts.
  `inputs/fields.json` lists expected discriminants and 2-adic valuations
  of the class numbers.
- `review5000.zip` contains 498 additional class-number transcripts and
  2,500 GP outputs indexed by odd part. The recorded local run used
  PARI/GP 2.19.0. The archive contains data only.
- `check5000.py` and `resume5000.py` implement the two original routes.
  Both use `verifier/descent.gp`. The first driver supplied 1,877 completed
  outputs. The resumed driver supplied the other 623, allowing all available
  certified fields for each odd part.

New runs save compressed checkpoints with the actual GP inputs and outputs.
Use a fresh working directory when switching between versions.

Each sign has 22 labels, indexed by $j=0,11,20,21,\ldots,39$. The final
classification has 30 fifth powers, 382 further squares, 12,796 short
witnesses, 89,320 quadratic exclusions and 7,472 joint exclusions.
The only change from the initial classification is $(-1007,11,34)$.
This label reached the joint test with $m=16112$, whose class number 50
was already certified. The two pairs failed at 29 and 3. This accounts
for the change from 3,806 predicted quintic fields to 3,807 fields used.
Across the joint exclusions, the recorded outputs list 25,233 pairs.
An event code of 5 denotes the test at 5.

The offline check verifies the archived calculations to the extent above.
It relies on the recorded GP computations for the class groups,
the construction of representatives and the local exclusions performed
in GP. The descent, the perfect-power cases and the justification of
the short witnesses are proved in the paper. The [overlap check](../grid/README.md)
shows that the 16,236 triples with $\rho=11$ and $w\le737$ in
[bounds45](../bounds45/README.md) are all included here. They count only
towards Computation 8.8.
