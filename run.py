"""Check the archived data and the signed grids of the five-signature paper."""
import argparse
from collections import Counter
from hashlib import sha256
import io
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
HERE = ROOT / "computations" / "4511"


def grid():
    """Derive the cases directly from Lemma 7.1 and compare with the final records."""
    indices = {11*a if 11*a < 20 else 20 + (11*a) % 20 for a in range(22)}
    if indices != {0, 11, *range(20, 40)}:
        raise ValueError("wrong valuation residues")
    # The first two entries come from a=0,1. The other twenty repeat periodically.
    odds = range(1, 5000, 2)
    expected = {(sign*w, j) for sign in (-1, 1) for w in odds for j in indices}
    seen = {}
    with ZipFile(HERE / "inputs" / "handoff.zip") as handoff:
        with ZipFile(io.BytesIO(handoff.read("certificates.zip"))) as cert:
            short = json.loads(cert.read("short.json"))[2]
    for s, j, _ in short:
        if (s, j) in seen:
            raise ValueError(f"duplicate short case {(s, j)}")
        seen[s, j] = "T"
    with ZipFile(HERE / "review5000.zip") as records:
        for w in odds:
            output = json.loads(records.read(f"sieve/{w}.json"))["out"]
            for line in output.splitlines():
                tag, _, raw = line.partition(" ")
                if tag not in {"F", "S", "Q", "R"}:
                    continue
                s, p, j, *_ = json.loads(raw)
                if abs(s) != w or p != 11 or (s, j) in seen:
                    raise ValueError(f"unexpected or repeated case {(s, p, j)}")
                seen[s, j] = tag
    if seen.keys() != expected:
        raise ValueError("the signed grid does not agree with the recorded cases")

    fifths = {b**5 for b in range(1, 6, 2)}
    for (s, j), tag in seen.items():
        fifth = abs(s) in fifths and j % 5 == 0
        square = s > 0 and isqrt(s)**2 == s and j % 2 == 0
        if (tag == "F") != fifth or (tag == "S") != (square and not fifth):
            raise ValueError(f"incorrect perfect-power classification at {(s, j)}")
    counts = Counter(seen.values())
    if counts != dict(F=30, S=382, T=12796, Q=89320, R=7472):
        raise ValueError(f"unexpected classification {counts}")
    fourth_row = {(w, j) for w in range(727, 738, 2) for j in indices}
    if len(fourth_row) != 132 or not fourth_row <= seen.keys():
        raise ValueError("missing cases from Computation 7.8")
    print("PASS grid: 2 signs, 2500 odd parts, 22 valuations, 110000 cases.")
    print("PASS Computation 7.8: all 132 cases occur in Computation 7.11.")


def bounds():
    """Check the signed grids and all 500 saved results in two implementations."""
    folder = ROOT / "computations" / "bounds45"
    for script in ("check.py", "crosscheck.py", "quadratic_audit.py"):
        subprocess.run([sys.executable, "-B", script, "bounds45.zip"], cwd=folder, check=True)


def records():
    subprocess.run([sys.executable, "-B", "offline.py"], cwd=HERE, check=True)
    print("PASS records: archived GP runs and short proofs checked. GP was not run.")


def integrity():
    """Check the distribution before changing any tracked files or saving notebooks."""
    files = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if not path.is_relative_to(ROOT) or path in files or not path.is_file():
            raise ValueError(f"invalid or missing file: {name}")
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"file changed: {name}")
        files.add(path)
    if not files:
        raise ValueError("empty checksum list")
    print(f"PASS integrity: {len(files)} files match SHA256SUMS.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("all", "grid", "records", "integrity", "archives", "plan", "bounds"))
    task = parser.parse_args().task
    if sys.version_info < (3, 10) or not __debug__:
        sys.exit("Use Python 3.10 or later without -O.")
    if task == "integrity":
        integrity()
    if task in ("all", "archives"):
        subprocess.run([sys.executable, "-B", "check_archives.py"],
                       cwd=ROOT/"computations"/"sections-2-6", check=True)
    if task == "plan":
        subprocess.run([sys.executable, "-B", "check.py"],
                       cwd=ROOT/"computations"/"bounds45", check=True)
    if task in ("all", "bounds"):
        bounds()
    if task in ("all", "grid"):
        grid()
        sys.stdout.flush()
    if task in ("all", "records"):
        records()


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        sys.exit(f"FAIL: {exc}")
