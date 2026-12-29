"""Recompute the rho=11 local exclusions, using the archived quintic orders."""
import argparse
from collections import Counter, defaultdict
import os
from pathlib import Path
import subprocess
import sys
import time
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "computations" / "4511"
sys.path.insert(0, str(BASE))

from resume5000 import (JOBS, checked_record, decode, gp,
                        inventory, key, orders_for, phase, require)


def read_inputs():
    archive = BASE / "review5000.zip"
    print("Reading the preliminary classification before the w=1007 change.")
    expected, cert, todo, groups, _, hints, codes = inventory(replay_short=False)
    # Use only the short-witness labels for this stage. Their proofs are
    # replayed separately in offline.py. No other decision is taken from codes.
    skip = defaultdict(set)
    for (s, j), tag in codes.items():
        if tag == "short":
            skip[abs(s)].add((s, j))
    with ZipFile(archive) as z:
        for m in todo:
            entry = decode(z.read(f"classes/{m}.json"))
            require(key(m) not in cert, f"duplicate class data for {m}")
            cert[key(m)] = checked_record(m, entry, expected)
        old = {w: decode(z.read(f"sieve/{w}.json"))["out"].splitlines() for w in JOBS}
    # Always allow every certified field, including m=16112 at w=1007.
    orders = {w: orders_for(w, groups, cert, expected)[1] for w in JOBS}
    require(orders[1007][16112] == (16112, 51414768720050000, 50), "missing order 50")
    require(len(todo) == 498, "wrong number of additional class records")
    print(f"Loaded {len(todo)} additional class records.")
    return skip, orders, hints, old


def integral_source():
    # Change both calls in an in-memory copy. The two original drivers
    # remain available in computations/4511.
    src = gp.GP_SOURCE
    require(src.count("nfislocalpower(") == 2, "unexpected local tests")
    return (src.replace("nfislocalpower(", "checkedpower(")
            + "\n" + (HERE / "power.gp").read_text(encoding="ascii"))


def replay(args, exe, skip, orders, hints, old):
    gp.GP_SOURCE = integral_source()
    jobs = list(JOBS) if args.mode == "all" else [1007]
    reused = {}

    # A checkpoint needs both a valid GP transcript and the same GP request.
    def ident(w):
        return "GP 2.19.1\n" + gp.command(w, skip[w], hints, orders[w]).decode("ascii")

    def compute(w, stop):
        start = time.monotonic()
        _, out = gp.execute(exe, w, skip[w], hints, orders[w], stop)
        return dict(request=ident(w), out=out,
                    seconds=round(time.monotonic() - start, 3))

    def check(w, record):
        out = record["out"]
        require(record["request"] == ident(w),
                f"invalid checkpoint at w={w}")
        counts = gp.check_out(w, skip[w], out, orders[w])
        counts["short"] = len(skip[w])
        require(sum(counts[k] for k in ("short", "F", "S", "Q", "R")) == 44,
                f"label count at w={w}")
        for line in out.splitlines():
            if line.startswith("REUSE "):
                m, rep, _, _ = decode(line[6:])
                require(m not in reused and key(m) == key(rep), f"invalid field at m={m}")
                reused[m] = rep
            elif line.startswith("R "):
                counts["pairs"] += len(decode(line[2:])[-1])
        if old[w] != out.splitlines():
            counts["changed"] = 1
            print(f"Transcript differs at w={w}. Inspect both results.", flush=True)
        return counts

    jobs.sort(key=lambda w: (w != 1007, -len(orders[w]), -w))
    output = args.work / args.mode
    done = phase("Local tests", jobs, compute, check, output, args.workers)
    total = Counter()
    for w in jobs:
        total.update(done[w])
    print("Counts including the short labels checked separately", dict(total))
    require(not total["changed"], "transcript differences require investigation")
    if args.mode == "sample":
        print("SAMPLE ONLY. w=1007, including (-1007,11,34), agrees with the archive.")
        return
    require(set(done) == set(range(1, 5000, 2)) and total["pairs"] == 25233
            and total["short"] == 12796 and total["Q"] == 89320 and total["R"] == 7472
            and total["F"] == 30 and total["S"] == 382
            and total["K"] == 3847 and total["L"] == 10572
            and total["AUX"] == 5 and total["FIVE"] == 1, "incomplete local replay")
    # Count only the fields actually used, not the larger list of available orders.
    representatives = set(reused.values())
    fields = {key(rep) for rep in representatives}
    require(len(reused) == 3847 and len(fields) == len(representatives) == 3807,
            "wrong number of quintic radicands or fields")
    print(f"Verified {len(reused)} radicands and {len(fields)} distinct quintic fields.")
    print(f"GP_REPLAY_PASS. All {len(done)} odd parts and {total['pairs']} pair tests agree.")
    print("Check short proofs separately with computations/4511/offline.py.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("sample", "powers", "all"))
    parser.add_argument("--gp", default=os.getenv("GP", "gp"))
    parser.add_argument("--workers", type=int, default=2, choices=range(1, 65), metavar="1..64")
    parser.add_argument("--work", type=Path, default=Path("replay-output"))
    args = parser.parse_args()
    start = time.monotonic()
    exe = gp.gp_path(args.gp)
    version = subprocess.run([exe, "-fq"], input=b"print(version())\n", capture_output=True,
                             timeout=12, check=True)
    require(not version.stderr.strip() and decode(version.stdout) == [2, 19, 1],
            "use GP 2.19.1 for this comparison")
    print("PARI/GP 2.19.1")
    skip, orders, hints, old = read_inputs()
    if args.mode == "powers":
        from powers import compare
        compare(exe, integral_source(), orders, old)
    else:
        replay(args, exe, skip, orders, hints, old)
    print(f"Elapsed {time.monotonic() - start:.1f} s")


if __name__ == "__main__":
    main()
