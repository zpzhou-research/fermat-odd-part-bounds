"""Hunter search at dyadic discriminant exponent 6, for all four pairs (b,c)."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent.parent
NEXT = ROOT / "next"
sys.path.insert(0, str(NEXT))

from finish import check
from graeffe import build
from tables import bounds, make_tables, ramified, save


# The fourth pair uses the original, resumable full search in next/run.py.
FIRST_THREE = ((6, 4, 5), (6, 4, 7), (6, 6, 5))


def generate_tables():
    make_tables()
    save("b4", ramified(5, [(1, 1, 2, 4)]))
    save("c5", ramified(7, [(1, 2, 5), (1, 1, 6)]))
    sizes = {"m8": 58656, "m3": 3288, "b4": 315, "b6": 125, "c5": 448, "c7": 49}
    for name, expected in sizes.items():
        data = Path(name + ".dat").read_text().splitlines()
        assert len(data) == len(set(data)) == expected, name
        assert all(len(row.split()) == 8 for row in data), name


def search_one(executable, case):
    """Run all five trace labels and check every row by exact arithmetic."""
    print("Starting", case, flush=True)
    with open("caps.dat", "w") as stream:
        for t in range(5):
            caps, weights = bounds(*case, t)
            assert max(caps) < 10000
            print(*case, *caps, file=stream)
            for row in weights:
                print(*row, file=stream)
    build(*case)
    candidates = Path("candidates.txt")
    with candidates.open("w") as output:
        proc = subprocess.run([executable, *map(str, case)], stdout=output,
                              stderr=subprocess.PIPE, text=True, check=True)
    print(proc.stderr, end="", flush=True)
    messages = proc.stderr.splitlines()
    assert len(messages) == 6
    for t, message in enumerate(messages[:5]):
        assert tuple(map(int, message.split()[:4])) == (*case, t)
    assert messages[5].startswith("Candidates for exact check: ")
    expected = int(messages[5].split()[-1])
    with candidates.open() as stream:
        for line in stream:
            row = tuple(map(int, line.split()))
            assert len(row) == 11 and row[:3] == case and row[3] in range(5)
    totals = check(candidates)
    if totals[0] != expected or totals[-1]:
        raise RuntimeError(f"{case} has missing or unresolved candidates: {totals}")
    print("PASS", case, totals, flush=True)


def first_three():
    # Tables and Graeffe bounds are relative to the working directory.
    original = Path.cwd()
    with TemporaryDirectory() as name:
        try:
            os.chdir(name)
            generate_tables()
            exe = Path.cwd() / ("octic.exe" if os.name == "nt" else "octic")
            subprocess.run([os.getenv("CXX", "g++"), "-std=c++17", "-O3",
                            ROOT / "fast" / "octic.cpp", "-o", exe], check=True)
            for case in FIRST_THREE:
                search_one(exe, case)
        finally:
            os.chdir(original)
    print("PASS first three discriminants.", flush=True)


def main():
    if sys.version_info < (3, 10) or not __debug__:
        raise SystemExit("Run Python 3.10 or later without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--first-three", action="store_true", help="omit (6,6,7)")
    group.add_argument("--last-only", action="store_true", help="run only (6,6,7)")
    parser.add_argument("--jobs", type=int, default=3, help="workers for (6,6,7)")
    parser.add_argument("--work", type=Path, default=Path("work"),
                        help="checkpoint directory for (6,6,7)")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if not args.last_only:
        first_three()
    if not args.first_three:
        print("Starting (6,6,7), full Hunter bound, all five trace labels.", flush=True)
        subprocess.run([sys.executable, "-B", NEXT / "run.py", "--mode", "full",
                        "--jobs", str(args.jobs), "--work", args.work.resolve()], check=True)
    if not (args.first_three or args.last_only):
        print("PASS all four discriminants at dyadic exponent 6.")


if __name__ == "__main__":
    main()
