"""Compare a complete (6,6,7) run with the reference data in next/full.zip.

The input is either the ordinary/full directory made by next/run.py or a
second ZIP with the same layout as full.zip. No search is started here.
"""
import argparse
from contextlib import nullcontext
from pathlib import Path
from zipfile import ZipFile


REFERENCE = Path(__file__).resolve().parents[1] / "next" / "full.zip"


def check_names(archive, expected):
    names = archive.namelist()
    if len(names) != len(expected) or set(names) != expected:
        raise ValueError("Missing, repeated or unexpected entries in " + str(archive.filename))


def batch_data(archive, stem):
    """Keep all counters and all rows in order. Disregard only time and line endings."""
    header, summary = archive.read(stem + ".log").splitlines()
    counters, sep, elapsed = header.partition(b" elapsed ")
    rows = archive.read(stem + ".txt").splitlines()
    if not sep or not elapsed or summary != f"Candidates for exact check: {len(rows)}".encode():
        raise ValueError(f"Invalid log for {stem}")
    return counters, rows


def checkpoint(folder, stem):
    # The driver includes the build and range in each checkpoint member name.
    member = "ordinary/full/" + stem
    with ZipFile(folder / (stem + ".zip")) as z:
        check_names(z, {member + ".log", member + ".txt"})
        return batch_data(z, member)


def compare(source):
    if source.resolve() == REFERENCE.resolve():
        raise ValueError("Supply the output of a separate run.")
    run = nullcontext(None) if source.is_dir() else ZipFile(source)
    with ZipFile(REFERENCE) as ref, run as other:
        expected = set()
        total = 0
        for t, count in enumerate((14, 41, 26, 53, 22)):
            name = f"t{t}/prefixes.txt"
            expected.add(name)
            keys = ref.read(name).splitlines()
            fresh = other.read(name) if other else (source / name).read_bytes()
            if len(set(keys)) != count or len(keys) != count or fresh.splitlines() != keys:
                raise ValueError(f"Prefix mismatch in {name}")
            rows = 0
            for key in keys:
                a, b = map(int, key.split())
                stem = f"t{t}/{a}_{b}"
                expected.update((stem + ".log", stem + ".txt"))
                old = batch_data(ref, stem)
                new = batch_data(other, stem) if other else checkpoint(source, stem)
                if old[0] != new[0]:
                    raise ValueError(f"Search counters differ in {stem}")
                if old[1] != new[1]:
                    raise ValueError(f"Candidate rows differ in {stem}")
                rows += len(new[1])
            print(f"t={t}  batches={count}  polynomials={rows}")
            total += rows
        check_names(ref, expected)
        if other:
            check_names(other, expected)
        if total != 321743:
            raise ValueError(f"Unexpected number of candidates: {total}")
    print("PASS 156 batches. All prefixes, search counters and 321743 candidate rows agree.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    compare(parser.parse_args().source)
