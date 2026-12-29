"""Check the archived data and the signed grids of the five-signature paper."""
import argparse
from collections import Counter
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
    """Derive the cases directly from Lemma 8.1 and compare with the final records."""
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
        raise ValueError("incomplete grid for positive odd parts from 727 to 737")
    print("PASS grid: 2 signs, 2500 odd parts, 22 valuations, 110000 cases.")
    print("PASS overlap: Computation 8.8 includes all 132 cases for positive odd parts 727 to 737.")


def check_bounds_grid(*args):
    """Use the row numbers in the bounds45 table for the archived grid."""
    # The GP driver compares the full text of check.py with the checkpoint.
    # Keep that file intact. Its first group spans both computations in
    # Section 8, and its second covers just part of Computation 8.8.
    folder = ROOT / "computations" / "bounds45"
    result = subprocess.run(
        [sys.executable, "-B", "check.py", *args], cwd=folder,
        stdout=subprocess.PIPE, text=True,
    )
    report = result.stdout
    if result.returncode == 0:
        report = report.replace("Computation 7.7 has", "Archive rows 1-3 have")
        report = report.replace("and 7.8 has", "and row 4 has")
        report = report.replace("Computation 7.7 by stage:", "Archive rows 1-3 by stage:")
        report = report.replace("Computation 7.8 by stage:", "Archive row 4 by stage:")
    print(report, end="", flush=True)
    result.check_returncode()


def bounds():
    """Check the signed grids and all 500 saved results in two implementations."""
    folder = ROOT / "computations" / "bounds45"
    check_bounds_grid("bounds45.zip")
    for script in ("crosscheck.py", "quadratic_audit.py"):
        subprocess.run([sys.executable, "-B", script, "bounds45.zip"], cwd=folder, check=True)


def records():
    subprocess.run([sys.executable, "-B", "offline.py"], cwd=HERE, check=True)
    print("PASS records. Archived GP outputs and short proofs checked. See replay4511/all.txt for the separate local tests.")


def calculation(path, *args):
    program = ROOT / "computations" / path
    subprocess.run([sys.executable, "-B", program.name, *args],
                   cwd=program.parent, check=True)


def seven():
    """Small computations in Section 2, without regenerating the full box."""
    calculation("seven/bridge.py")
    calculation("seven/tri_check.py")
    calculation("box457/check.py")
    print("PASS seven. Checked local identities, a small rectangle and saved survivors.",
          flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=(
        "all", "seven", "box457", "divisibility457", "octic-saved",
        "archives", "plan", "bounds", "grid", "records",
    ))
    task = parser.parse_args().task
    if sys.version_info < (3, 10) or not __debug__:
        sys.exit("Use Python 3.10 or later without -O.")
    if task == "divisibility457":
        calculation("divisibility457/verify.py")
    if task == "box457":
        calculation("box457/check.py")
    if task in ("seven", "all"):
        seven()
    if task in ("octic-saved", "all"):
        calculation("octic/next/checksaved.py")
    if task == "all":
        for filename, args in [
            ("descent23.py", []),
            ("uniform35/scalar.py", []),
            ("uniform35/verify.py", ["--compare"]),
            ("ray37.py", []),
            ("extra45.py", []),
            ("grid/check.py", []),
            ("grid/check311.py", []),
        ]:
            if filename == "grid/check.py":
                print("Computations 8.7 and 8.8: comparing the two sets of signed triples.", flush=True)
            path = ROOT / "computations" / filename
            subprocess.run([sys.executable, "-B", path.name, *args], cwd=path.parent, check=True)
    if task in ("all", "archives"):
        print("Checking the records for Sections 3, 4, 6 and 7.", flush=True)
        subprocess.run([sys.executable, "-B", "check_archives.py"],
                       cwd=ROOT/"computations"/"sections-2-6", check=True)
    if task == "plan":
        check_bounds_grid()
    if task in ("all", "bounds"):
        print("Section 8: checking the four rows in computations/bounds45/README.md.", flush=True)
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
