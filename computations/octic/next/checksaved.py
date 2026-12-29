"""Check the 156 Hunter batches for (6,6,7) and repeat the final tests.

The saved rows do not establish that the enumeration is complete.
Use run.py --mode full with an empty work directory for a fresh search.
"""
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from finish import check
from tables import bounds, prod, ring_char, unramified, ramified


HERE = Path(__file__).resolve().parent
COUNTS = [14, 41, 26, 53, 22]
EXPECTED = [
    (24742, 382, 84, 0),
    (84302, 754, 180, 0),
    (65353, 1243, 186, 0),
    (85426, 846, 258, 0),
    (61920, 1178, 236, 0),
]


def possible_prefixes(t, tables):
    """Enumerate a2,a3 directly, without the C++ search tree."""
    cap, weights = bounds(6, 6, 7, t)
    # 8^2 b_2 = 64 a_2 - 28 t^2, 8^3 b_3 = 512 a_3 - 384 t a_2 + 112 t^3.
    # These intervals contain the full shifted intervals for 0 <= t <= 4.
    assert cap[2:4] == [34, 187] and 0 <= t <= 4
    for a in range(-34, 42):
        y = abs(64*a - 28*t*t)//4
        if y >= 16*cap[2]:
            continue
        for b in range(0 if not t else -330, 331):
            v = abs(512*b - 384*t*a + 112*t**3)//32
            if v >= 16*cap[3]:
                continue
            if any(row[0]*256 + row[2]*y*y + row[3]*v*v > 256*10**10
                   for row in weights):
                continue
            if all((t % m, a % m, b % m) in allowed for m, allowed in tables.items()):
                yield a, b


def read_tables():
    """Build the sets of local triples needed above."""
    three = set()
    for degrees in ((1, 3, 4), (8,), (1, 1, 6), (1, 2, 5)):
        three |= prod([unramified(3, d) for d in degrees], 3)
    rings = [{ring_char(x) for x in product(range(8), repeat=d)} for d in (3, 5)]
    all_rows = {8: prod(rings, 8), 3: three,
                5: ramified(5, [(1, 2, 5), (2, 6), (1, 7)]),
                7: ramified(7, [(1, 7), (8,)])}
    return {m: {row[1:4] for row in rows} for m, rows in all_rows.items()}


def verify():
    tables = read_tables()
    output = []
    with TemporaryDirectory() as tmp, ZipFile(HERE / "full.zip") as archive:
        assert len(archive.namelist()) == len(set(archive.namelist())) == len(COUNTS) + 2*sum(COUNTS)
        for t, count in enumerate(COUNTS):
            path = f"t{t}"
            keys = archive.read(path + "/prefixes.txt").splitlines()
            pairs = [tuple(map(int, line.split())) for line in keys]
            assert len(pairs) == len(set(pairs)) == count
            assert set(pairs) == set(possible_prefixes(t, tables))
            file = Path(tmp) / "candidate.txt"
            with file.open("wb") as target:
                for a, b in pairs:
                    batch = f"{path}/{a}_{b}"
                    raw = archive.read(batch + ".txt")
                    log = archive.read(batch + ".log")
                    header, summary = log.decode().splitlines()
                    assert tuple(map(int, header.split()[:4])) == (6, 6, 7, t)
                    assert summary == f"Candidates for exact check: {len(raw.splitlines())}"
                    for row in raw.splitlines():
                        x = tuple(map(int, row.split()))
                        assert len(x) == 11 and x[:6] == (6, 6, 7, t, a, b)
                    target.write(raw)
            result = check(file)
            print("trace", t, "batches", count, "counts", result, flush=True)
            assert not result[-1]
            output.append(result)
    assert output == EXPECTED
    print("PASS: records for all 156 batches and the final exact tests.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    verify()
