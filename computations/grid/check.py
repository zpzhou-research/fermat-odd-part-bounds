"""Check the disjoint grids against the archived labels and stage counts.

Only the Python standard library is used. The checks read transcripts as
data. For arithmetic checks see the two archive directories and README.md.
"""
from collections import Counter
from io import BytesIO
from json import loads
from math import gcd, isqrt
from pathlib import Path
from zipfile import ZipFile

BASE = Path(__file__).resolve().parents[1]


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def archive(name):
    return ZipFile(BASE / name)


def grid(columns, lo, hi):
    """For each column take a=0,1 and a complete period a=2,...,21."""
    out = set()
    for rho in columns:
        p0 = {21: 41, 7: 47}.get(rho, rho)
        require(p0 % 20 == rho % 20 and gcd(p0, 20) == 1, rho)
        indices = {n if n < 20 else 20+n % 20 for n in (a*p0 for a in range(22))}
        out.update((sign*w, rho, j) for w in range(lo, hi+1, 2)
                   for sign in (-1, 1) for j in indices)
    return out


def add(seen, key, tag):
    s, rho, j = key
    w = abs(s)
    require(key not in seen and gcd(rho, 10) == 1, key)
    seen.add(key)
    fifth = w in (1, 3**5, 5**5) and j % 5 == 0
    square = s > 0 and j % 2 == 0 and isqrt(w)**2 == w
    require((tag == "F") == fifth and (tag == "S") == (square and not fifth), key)


def initial():
    seen, stats, hits, late = set(), Counter(), Counter(), []
    with archive("bounds45/bounds45.zip") as old:
        for index in range(500):
            record = loads(old.read(f"bounds45\\ok\\{index:06d}.json"))
            w = 2*index+1
            require(record["task"] == w and record["status"] == "ok", index)
            for line in record["result"]["raw"].splitlines():
                if not line.startswith("ROW "):
                    continue
                raw, stage, *tail = loads(line[4:])
                key = tuple(raw)
                s, rho, j = key
                require(abs(s) == w and 1 <= stage <= 5, key)
                add(seen, key, "FSQLR"[stage-1])
                if rho == 11:
                    continue
                stats[stage] += 1
                if stage == 4:
                    require(rho == 13 and s >= 727, key)
                if stage != 5:
                    continue
                m, vs, us, events, kept = tail
                require(vs and len(events) == len(vs)*len(us), key)
                require(kept == [[u, v] for (u, v), q in
                        zip(((u, v) for u in us for v in vs), events) if q == 0], key)
                stats["empty"] += not us
                for q in events:
                    if q == 0:
                        hits[key] += 1
                    elif q == 5:
                        stats["at5"] += 1
                    elif q > 499:
                        late.append((key, q))
                    else:
                        require(2 < q <= 499 and gcd(q, 10*w) == 1, (key, q))
                        stats["aux"] += 1
    require(stats == {1: 80, 2: 683, 3: 41743, 4: 22, 5: 8400,
                      "empty": 412, "at5": 1098, "aux": 18207}, stats)
    require(late == [((539, 13, 23), 1021)], late)
    require(hits == {(s, 21, 0): 1 for s in (-31, 13, 17, 33, 113)}, hits)
    print("Outside rho=11, stages 1 to 5:", *(stats[k] for k in range(1, 6)))
    print("Empty quintic lists:", stats["empty"])
    count = stats["at5"] + stats["aux"] + len(late) + sum(hits.values())
    print("Pairs:", count, "at 5:", stats["at5"], "auxiliary through 499:", stats["aux"])
    print("Later obstructions:", late)
    print("Remaining pairs:", sorted(hits.items()))
    return seen


def extended():
    seen, stats, events = set(), Counter(), Counter()
    with archive("4511/inputs/handoff.zip") as package:
        with ZipFile(BytesIO(package.read("certificates.zip"))) as proofs:
            for s, j, _ in loads(proofs.read("short.json"))[2]:
                add(seen, (s, 11, j), "T")
                stats["T"] += 1
    with archive("4511/review5000.zip") as records:
        for w in range(1, 5000, 2):
            for line in loads(records.read(f"sieve/{w}.json"))["out"].splitlines():
                tag, _, raw = line.partition(" ")
                if tag not in ("F", "S", "Q", "R"):
                    continue
                s, rho, j, *tail = loads(raw)
                key = (s, rho, j)
                require(abs(s) == w and rho == 11, key)
                add(seen, key, tag)
                stats[tag] += 1
                if tag == "R":
                    m, nv, nu, codes = tail
                    require(nv and len(codes) == nv*nu and all(codes), key)
                    stats["empty"] += nu == 0
                    events.update(codes)
                    if 5 in codes:
                        require(key == (399, 11, 0), key)
    require(stats == dict(F=30, S=382, T=12796, Q=89320, R=7472, empty=958), stats)
    require(sum(events.values()) == 25233 and events[5] == 1
            and sorted(q for q in events.elements() if q > 499) == [509,521,601,601,641], events)
    print("rho=11, fifth, square, short, quadratic, joint:", *(stats[k] for k in "FSTQR"))
    print("Empty quintic lists:", stats["empty"], "pairs:", sum(events.values()))
    return seen


if __name__ == "__main__":
    first = grid([21, 23, 7, 29, 13, 17, 19], 1, 225)
    second = grid([13], 227, 999)
    third = grid([11], 1, 4999)
    old, new = initial(), extended()
    overlap = grid([11], 1, 737)
    require((len(first), len(second), len(third)) == (33900, 17028, 110000), "row sizes")
    require(new == third and old == first | second | overlap, "archived labels")
    require(old & new == overlap and len(overlap) == 16236, "overlap")
    require(len(old | new) == 160928, "union")
    print("PASS: 67164 original labels, 16236 also in the complete rho=11 column.")
    print("Distinct labels: 33900 + 17028 + 110000 = 160928.")
