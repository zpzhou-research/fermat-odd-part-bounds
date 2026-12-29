"""Replay selected odd parts with full certification, or compare all local tests.

The optional --local mode omits bnfcertify in quintic fields only. It does not
replace a certified run. In either mode, GP receives the same grids, parameters
and random seeds as in the recorded jobs, never a list of expected classes.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import permutations
from collections import Counter
import json
import os
from pathlib import Path
import shutil
import subprocess
from zipfile import ZipFile

import bounds45
import gp45

HERE = Path(__file__).resolve().parent
SAMPLE = (1, 5, 9, 13, 17, 31, 33, 113, 121, 225, 243, 539, 725, 837, 999)


def same_matrix(a, b):
    """Allow permutations of u and v, preserving the entire event matrix.

    For a fixed order on the shorter side of a matrix, sorting the vectors
    on its other side gives the orbit under all permutations of that side.
    In the published data the shorter side has length at most eight.
    """
    if a[5] == b[5]:
        return True
    nv, nu = map(len, a[3:5])
    def matrix(events):
        rows = [tuple(events[i*nv:(i+1)*nv]) for i in range(nu)]
        return list(zip(*rows)) if nv > nu else rows
    source, target = matrix(a[5]), sorted(matrix(b[5]))
    return any(sorted(tuple(row[i] for i in order) for row in source) == target
               for order in permutations(range(min(nu,nv))))


def compare(actual, saved):
    if actual == saved:
        return "identical"
    tag, payload = actual.split(" ", 1)
    saved_tag, saved_payload = saved.split(" ", 1)
    a, b = json.loads(payload), json.loads(saved_payload)
    if tag != saved_tag:
        return None
    if tag == "FIELD" and a[:8] == b[:8] and [x[1:] for x in a[8]] == [x[1:] for x in b[8]]:
        return "class_coordinates"
    if (tag == "ROW" and a[:3] == b[:3] and a[1] == 5 and
            len(a[3]) == len(b[3]) and len(a[4]) == len(b[4]) and
            len(a[6]) == len(b[6]) and same_matrix(a,b)):
        return "list_indices" if a[5] == b[5] else "matrix_permutation"
    return None


def run(args, w, expected, executable):
    grid = bounds45.grid(w)
    program = gp45.ENGINE.read_text(encoding="ascii")
    request = (program + "\n{\niferr(recompute(" + str(w) + ", [\n" +
               ",\n".join(json.dumps(t) for t in grid) +
               '\n]),e,print("ERROR ",e);quit(1));quit(0);\n}\n')
    if request != program + expected["process"]["call"]:
        raise ValueError(f"GP input mismatch for w={w}")
    if args.local:
        old = 'sure(bnfcertify(B)==1,"full certification failed");'
        if request.count(old) != 1:
            raise ValueError("Unrecognized certification call")
        request = request.replace(old, "if(k==5," + old[:-1] + ");")
    proc = subprocess.run([executable, "-fq", "-s", "192M"], input=request.encode("ascii"),
                          capture_output=True, timeout=7200, check=True)
    if proc.stderr.strip():
        raise RuntimeError(f"w={w}, stderr: {proc.stderr.decode(errors='replace')[-300:]}")
    actual = proc.stdout.decode("ascii").splitlines()
    saved = expected["raw"].splitlines()
    gp45.parse(w, grid, "\n".join(actual))
    gp45.parse(w, grid, expected["raw"])
    different = Counter()
    for i, (a,b) in enumerate(zip(actual, saved, strict=True),1):
        if a == b:
            continue
        event = compare(a,b) if args.local else None
        if not event:
            raise ValueError(f"w={w}, line {i}. Actual {a!r}, archived {b!r}")
        different[event] += 1
    return (len(grid), sum(s.startswith("FIELD [5,") for s in actual),
            sum(s.startswith("FIELD [4,") for s in actual), int(not different), different)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.environ.get("GP", "gp"))
    parser.add_argument("--workers", default=1, type=int)
    parser.add_argument("--local", action="store_true", help="Skip quintic certification only")
    select = parser.add_mutually_exclusive_group()
    select.add_argument("--all", action="store_true", help="Compare every job")
    select.add_argument("--odd", nargs="+", type=int, help="Odd parts to compare")
    args = parser.parse_args()
    exe = shutil.which(args.gp)
    if not exe:
        parser.error("GP 2.19.1 is required. Supply --gp PATH.")
    odds = list(range(1, 1000, 2)) if args.all else list(args.odd or SAMPLE)
    if len(set(odds)) != len(odds) or any(x not in range(1, 1000, 2) for x in odds):
        parser.error("Use distinct odd integers between 1 and 999.")
    print("GP 2.19.1 transcript comparison, ignoring line endings.", flush=True)
    print("Quintic certification omitted. Compare event matrices up to row and column permutations." if args.local
          else "Full bnfcertify for both fields in each selected job.", flush=True)
    if len(odds) <= 30:
        print("Odd parts:", *odds, flush=True)
    with ZipFile(HERE/"bounds45.zip") as z:
        manifest, = [n for n in z.namelist() if n.endswith("manifest.json")]
        if json.loads(z.read(manifest))["program"] != gp45.ENGINE.read_text(encoding="ascii"):
            raise ValueError("GP program mismatch")
        records = {obj["task"]:obj["result"] for name in z.namelist()
                   if "/ok/" in name.replace(chr(92), "/") for obj in [json.loads(z.read(name))]}
    if set(records) != set(range(1,1000,2)):
        raise ValueError("Incomplete archived job set")
    counts = [0,0,0,0]
    differences = Counter()
    with ThreadPoolExecutor(args.workers) as pool:
        for i, ns in enumerate(pool.map(lambda w:run(args,w,records[w],exe), odds),1):
            differences.update(ns[4])
            for k, n in enumerate(ns[:4]):
                counts[k] += n
            if i%50 == 0:
                print(f"Compared {i}/{len(odds)} jobs.",flush=True)
    print(f"Jobs identical line for line: {counts[3]}/{len(odds)}.")
    if differences:
        print("Lines differing by category:", dict(sorted(differences.items())))
    print(f"PASS {len(odds)} jobs, {counts[0]} rows, {counts[1]} quadratic and "
          f"{counts[2]} quintic FIELD records. All comparisons passed.")


if __name__ == "__main__":
    main()
