"""Exhaustive, resumable search for part or all of the Hunter range (6,6,7)."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import os
import subprocess
import sys
import time
from zipfile import ZipFile, ZIP_DEFLATED

from finish import check
from graeffe import build
from tables import bounds


ROOT = Path(__file__).resolve().parent
FILES = ("run.py", "finish.py", "tables.py", "graeffe.py", "octic.cpp")
INPUT = (6, 6, 7)


def build_inputs(work, trace, cutoff):
    path = work / f"t{trace}"
    path.mkdir(exist_ok=True)
    for name in ("m8.dat", "m3.dat", "b6.dat", "c7.dat"):
        (path / name).write_bytes((work / name).read_bytes())
    cap, weights = bounds(*INPUT, trace, cutoff=cutoff)
    assert max(cap) < 10000
    with (path / "caps.dat").open("w") as stream:
        print(*INPUT, *cap, file=stream)
        for row in weights:
            print(*row, file=stream)
    build(*INPUT, path / "graeffe.dat", cutoff=cutoff)
    return path


def work_directory(args):
    """Keep the inputs to each search fixed when resuming."""
    build = "sanitize" if args.sanitize else "ordinary"
    work = args.work.resolve() / build / args.mode
    sources = work / "sources"
    if not work.exists():
        sources.mkdir(parents=True)
        for name in FILES:
            (sources / name).write_bytes((ROOT / name).read_bytes())
    for name in FILES:
        saved = sources / name
        if not saved.is_file() or saved.read_bytes() != (ROOT / name).read_bytes():
            raise ValueError(f"Missing or changed {name}. Use a fresh --work directory.")
    return work


def search(path, command, key):
    """Save a completed batch only after checking the process and its output."""
    a2, a3 = key
    batch = path / f"{a2}_{a3}.zip"
    # The member names identify the build, range, trace and two coefficients.
    stem = f"{path.parent.parent.name}/{path.parent.name}/{path.name}/{a2}_{a3}"
    reuse = batch.exists()
    if reuse:
        with ZipFile(batch) as saved:
            assert sorted(saved.namelist()) == [stem + ".log", stem + ".txt"]
            raw = saved.read(stem + ".txt")
            log = saved.read(stem + ".log")
    else:
        result = subprocess.run(command + [str(a2), str(a3)], cwd=path,
                                capture_output=True, check=True)
        raw, log = result.stdout, result.stderr
    header, summary = log.decode().splitlines()
    trace = int(path.name[1:])
    assert tuple(map(int, header.split()[:4])) == (*INPUT, trace)
    rows = raw.splitlines()
    assert summary == f"Candidates for exact check: {len(rows)}"
    assert not raw or raw.endswith(b"\n")
    for row in rows:
        values = tuple(map(int, row.split()))
        assert len(values) == 11 and values[:6] == (*INPUT, trace, a2, a3)
    if not reuse:
        temp = batch.with_suffix(".tmp")
        with ZipFile(temp, "w", compression=ZIP_DEFLATED) as saved:
            saved.writestr(stem + ".txt", raw)
            saved.writestr(stem + ".log", log)
        temp.replace(batch)
    return raw


def run(args):
    work = work_directory(args)
    exe = work / "octic"
    flags = ["-std=c++17", "-O3"]
    if args.sanitize:
        flags.extend(["-fsanitize=undefined", "-fno-sanitize-recover"])
    subprocess.run([os.getenv("CXX", "g++"), *flags, ROOT / "octic.cpp", "-o", exe], check=True)
    subprocess.run([sys.executable, "-B", ROOT / "tables.py"], cwd=work, check=True)
    choices = {"short": [48]*5, "extended": [59,54,59,54,59], "full": [0]*5}
    # A zero cutoff asks for the complete Hunter bound in both arithmetic modules.
    pending = []
    jobs = {}
    start = time.monotonic()
    for t, cutoff in enumerate(choices[args.mode]):
        path = build_inputs(work, t, cutoff)
        command = [str(exe), *map(str, INPUT), str(t)]
        scan = subprocess.run(command + ["--prefixes"], cwd=path, check=True,
                              capture_output=True, text=True)
        keys = [tuple(map(int, row.split())) for row in scan.stdout.splitlines()]
        assert keys and len(keys) == len(set(keys))
        (path / "prefixes.txt").write_text(scan.stdout)
        jobs[t] = [(path, command, key) for key in keys]
        pending.extend(jobs[t])
        print("trace label", t, "cutoff", cutoff or "Hunter",
              "prefixes", len(keys), flush=True)
    if args.second is not None:
        if args.trace is None:
            raise ValueError("--second needs --trace")
        jobs[args.trace] = [job for job in jobs[args.trace] if job[2][0] == args.second]
        if not jobs[args.trace]:
            raise ValueError("No prefixes for the chosen second coefficient")
    if args.plan:
        print("Plan only. No exclusion.")
        return
    if args.trace is not None:
        pending = jobs[args.trace]
    outputs = {}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = {pool.submit(search, *job): (job[0],job[2]) for job in pending}
        for i, future in enumerate(as_completed(tasks),1):
            outputs[tasks[future]] = future.result()
            if i % 10 == 0 or i == len(tasks):
                print(i, "/", len(tasks), "batches", round(time.monotonic()-start), "s",
                      flush=True)
    ok = True
    for t, items in jobs.items():
        if args.trace is not None and t != args.trace:
            continue
        suffix = "" if args.second is None else f"-a2-{args.second}"
        result = work / f"output-{t}{suffix}.txt"
        with result.open("wb") as out:
            for path, _, key in items:
                out.write(outputs[path, key])
        totals = check(result)
        print("trace label", t, "counts", totals, flush=True)
        if totals[-1]:
            ok = False
    if not ok:
        raise SystemExit("Candidates remain. No exclusion.")
    print("PASS (6,6,7)", args.mode,
          "all five trace labels" if args.trace is None else f"trace label {args.trace} only",
          "" if args.second is None else f"second coefficient {args.second} only")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("short","extended","full"), default="short")
    parser.add_argument("--trace", type=int, choices=range(5))
    parser.add_argument("--second", type=int, help="restrict to a2 after setting --trace")
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--work", type=Path, default=Path("work"))
    parser.add_argument("--sanitize", action="store_true")
    parser.add_argument("--plan", action="store_true")
    run(parser.parse_args())
