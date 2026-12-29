# Computation 8.8 with integral local representatives

This calculation covers the column with representative 11. The
[archive](../computations/4511/README.md) contains the original PARI/GP
2.19.0 local transcripts. Keep that directory unchanged. These commands use
PARI/GP 2.19.1 and Python 3.10 or later, with the Python standard library.
Run them at the repository root. If necessary append `--gp /path/to/gp` to
each command that runs GP, or set the environment variable `GP`.

## One example

```sh
python -B replay4511/replay.py sample
```

At $w=1007$, 10 of the 44 signed labels have short witnesses. Of the other
34 labels, the quadratic calculation excludes 29. The remaining five use
14 pairs in all. For $(-1007,11,34)$ the certified order in the field with
$m=16112$ is 50. The two pairs fail at 29 and 3. The output ends with
`SAMPLE ONLY` and a timing. The local transcript is in
`replay-output/sample/1007.json.gz`.

## Two checks for the full column

```sh
python -B computations/4511/offline.py
python -B replay4511/replay.py all --workers 4
```

1. Require `OFFLINE_RECORDS_PASS`. This checks the grid, all 12,796 short
   witnesses, the class-number records and the historical GP requests and
   responses. It also checks the preliminary small congruences.
2. Require `GP_REPLAY_PASS`. For each odd $w$ from 1 through 4,999 the
   second command starts a new GP process unless it finds a valid local
   checkpoint. It recomputes the GP part of the argument on both signs,
   skipping exactly the labels with short witnesses checked in step 1.
   Check for 30 fifth powers, 382 further squares, 89,320 quadratic
   exclusions and 7,472 joint exclusions, with 25,233 pairs in all.

The second command first reads the transcripts from `inputs/handoff.zip`
and `inputs/previous.json`, then reads all 498 additional class-number
transcripts directly from `review5000.zip`. The inventory's initial
prediction involves 3,806 fields. The driver allows **all** certified fields
for each $w$, so the extra field for $(-1007,11,34)$ is available. The final
count of 3,807 fields in 3,847 presentations comes from the REUSE rows
actually emitted by GP. Each such row gives a radicand $m$ and the
representative used for its class number. The driver checks that their
valuation vectors modulo 5 span the same line, then counts distinct
radicands, distinct representatives and distinct lines. GP checks each
discriminant and class number against its transcript and certifies the
quadratic class data anew. The two commands rely on the archived quintic
class numbers and the mathematical reductions in the paper.

For each fresh output, `gp.check_out` checks the set of labels and requires one
recorded obstruction for every pair. For an R row with $n$ quadratic and
$t$ quintic representatives it requires $nt$ event codes, possibly zero.
The replay then compares every line in order with the archive, including
every list of event codes, ignoring only the line endings. An event code 5
denotes the test at 5. A difference in the choice or order of representatives
can change the transcript. In that event the comparison fails and requires
inspection even if all pairs are again excluded.

Use a fresh directory with `--work PATH` for a new computation. By default
files go in `replay-output/all/`. A compressed checkpoint contains the full GP
request and response and the elapsed time in seconds. Repeat the same command after interruption. Only completed
jobs are saved and every saved transcript is checked again. Use only
checkpoints from your own run. Each worker starts with 64 MiB of GP stack
and can retry with up to 512 MiB. Reduce `--workers` if necessary. The
program reports completed odd parts, active workers and elapsed time.
Jobs with more certified fields are scheduled first. Their cost varies too
much for extrapolation from the first few jobs.

## Why the local tests are valid

[PARI/GP 2.19.1, fix F4](https://pari.math.u-bordeaux.fr/archives/pari-announce-26/msg00007.html)
concerns `nfislocalpower` on nonintegral inputs. The driver redirects the
two calls in an in-memory copy of [descent.gp](../computations/4511/verifier/descent.gp)
to [power.gp](power.gp). Let $d$ be the common denominator of the coordinates
of $h$ in an integral basis. Then $h d^k=(dh)d^{k-1}$ is integral, and
multiplication by $d^k$ preserves membership in the local group of $k$th
powers. GP checks integrality and that $d$ is prime to the rational prime
below the tested place. The full replay uses only the integral input.

The following optional comparison takes the same integral result for the
decision and additionally evaluates each nonintegral input in 2.19.1.

```sh
python -B replay4511/replay.py powers
```

In the quadratic field the only possible denominator comes from a quotient
of the two prime ideals above 2. Thus it suffices to repeat the 608 L rows
allowing this quotient. In the quintic field the local fourth-power test
requires an odd prime $q$ with $5$ dividing the positive valuation $v_q(w)$.
Since $w<5000$, this implies $3^5$ or $5^5$ divides $w$. These odd parts have
nine REUSE rows and the corresponding nine K rows. Check for
`POWER_CHECK_PASS`, agreement of all 626 summary rows and equality in 128
fourth-power and 6,728 fifth-power comparisons. The original 2.19.0 summaries
do not record individual calls. This diagnostic compares the two inputs
within 2.19.1 only.

## Recorded run

The [example](sample.txt) and [representative comparison](powers.txt)
ran from scratch. For the [full computation](batch.txt), a batch driver
started with no saved jobs and ran the integral GP requests for every
odd part. The five workers took about 14½ minutes on a shared Linux host.
The slowest odd part was 2,053 and took about 287 seconds, overlapping
other jobs. Times will vary by machine and load.

The [final comparison](all.txt) used the 2,500 checkpoints from that batch.
That comparison checked each request and response. Its elapsed time measures
only this second stage. A clean run of `all` performs both stages. The
checkpoints are omitted here because every response agrees line by line
with the existing archive. The [coverage summary](coverage.txt) gives the totals.
