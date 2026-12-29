"""Cross-check saved records for Sections 3, 4, 6 and 7 without executing any archive."""
from collections import Counter
import ast
import csv
import io
import json
import re
from math import gcd, isqrt, prod
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent


def require(test, item):
    if not test:
        raise ValueError(str(item))


def rows(z, name):
    return list(csv.DictReader(io.StringIO(z.read(name).decode("utf-8"))))


def primes(bound):
    return [p for p in range(11, bound+1) if all(p % j for j in range(2, isqrt(p)+1))]


def square_cube(z):
    # The columns for 29, 31, 37 use the extension to 10^12, not the old smaller run.
    growth = "proof-23/odd23-growth/cert/"
    ext = "proof-23/extension/cert/"
    raw = Counter(int(t["case"]) for t in rows(z, growth+"raw.csv"))
    for p, n in [(11, 389), (17, 37), (19, 35), (23, 0)]:
        require(raw[p] == n, (p, n))
    require(sum(raw[p] for p in raw if p >= 41) == 198, "41 <= p < 83")
    require(sum(raw[p] for p in raw if p < 0) == 68, "p >= 83")
    for name, counts in [("raw", (768, 570, 31)), ("after", (25, 15, 2)), ("four", (1, 1, 2))]:
        table = rows(z, ext+name+".csv")
        require(Counter(int(t["p"]) for t in table) == dict(zip((29,31,37), counts)), name)
    cubic = rows(z, ext+"cubic.csv")
    cases = [(29,7,353), (31,5,599), (37,3,947), (37,11,619)]
    require([(int(t["p"]),int(t["H"]),int(t["l"])) for t in cubic] == cases, "descent cases")
    require([(int(t["p"]),int(t["H"]),int(t["s"])) for t in rows(z, ext+"four.csv")] ==
            [(p,h,l**4) for p,h,l in cases], "fourth powers")
    require([int(t["tested"]) for t in cubic] == [63162,775,0,74] and
            all(int(t["zeros"]) == 0 for t in cubic), "cubic descent counts")
    left = rows(z, growth+"left.csv")
    require(Counter(int(t["p"]) for t in left) == {11:80, 17:5}, "small primes")
    for p, minima in [(11,(37487,281901)), (17,(30401149,60802298))]:
        kept = [(abs(int(t["s"])), int(t["H"])) for t in left if int(t["p"]) == p]
        require((min(s for s,h in kept), min(s << h for s,h in kept)) == minima, p)
    t13 = [r for r in rows(z,"proof-23/odd23/cert/stages.csv")
           if r["p"] == "13" and r["first_failure"] != "small"]
    require(Counter(r["first_failure"] for r in t13) ==
            dict(at_p=140, factor=40, pair43=2, pair181=3, cube=1, kept=1), "13 stages")
    require([int(r["s"]) for r in t13 if r["first_failure"] == "kept"] == [-10950407], "13 endpoint")
    print("PASS (2,3,p), 3.6 and 3.9: selected counts, four descent cases and small-prime endpoints.")


def cube_fourth(z):
    old = json.loads(z.read("proof-34/log/extension.json"))["rows"]
    data = json.loads(z.read("proof-34/log/full34.json"))
    sel = [[p,E,d,s] for p,E,d,b,s in old if b == 0 and p in (11,13,17,19)]
    require(len(old) == 463 and data["hits"] == sel and len(set(map(tuple, sel))) == 295, "4.3 rows")
    require(Counter(r[0] for r in sel) == {11:269,13:26}, "4.3 counts")
    require(all(1 < abs(s) <= (10**10 if p <= 13 else 10**12) and gcd(s,6) == 1
                for p,E,d,s in sel), "4.3 range")
    require(len(data["retained"]) == 13 and all(t in sel and t[0] == 11 for t in data["retained"]),
            "4.3 final triples")
    print("PASS (3,4,p), 4.3: 269 + 26 initial triples, 13 retained at p = 11.")


def cube_fifth(z, extra):
    # The first level report is in the main archive, the other 207 in extra.
    meta = json.loads(z.read("evidence/run.json"))
    ref = json.loads(z.read("evidence/reference.json"))
    for key in ("P", "Q", "limit", "levels", "sources", "outputs"):
        require(meta[key] == ref[key], key)
    sources = sorted(s.split("/", 1)[1] for s in z.namelist()
                     if s.startswith("verification/") and s.endswith((".py", ".cpp")))
    require(len(sources) == 13 and sources == meta["sources"], "source list")
    levels = {(2,2):(46,2), (2,3):(226,6), (3,2):(406,2), (3,3):(2026,4)}
    reports = {f"p{p}_N{i}{j}.json" for p in primes(263) for i,j in levels}
    require(set(extra.namelist()) == reports - {"p11_N33.json"}, "level reports")
    names = reports | {"levels.csv", "points.txt", "ray.json", "ray.txt", "summary.json"}
    require(meta["outputs"] == sorted(names), "output list")
    payload = {name: extra.read(name) if name in extra.namelist() else z.read("evidence/"+name)
               for name in names}
    require(all(payload.values()), "empty output")
    require(meta["P"] == primes(263) and meta["limit"] == 2300000000000, "recorded run")
    exceptions = json.loads(payload["ray.json"])["exceptions"]
    aux = [q for q in primes(271) if q % 5 in (1,4)]
    outside = {p for q in aux for p in exceptions[str(q)]} | {0}
    products = {p: prod(q for q in aux if p not in exceptions[str(q)]) for p in outside}
    require(len(aux) == 27 and min(products.values()) == products[11] == 757550435609210329,
            "(3,5,p) archive minimum for auxiliary primes through 271")
    systems = set()
    candidates = {691:set(), 751:set()}
    for p in meta["P"]:
        for (i,j), (dimension,nlines) in levels.items():
            model = json.loads(payload[f"p{p}_N{i}{j}.json"])
            require((model["p"], model["level"], model["dimension"], model["endpoint"]) ==
                    (p, [i,j], dimension, meta["limit"]), (p,i,j))
            require(len(model["lines"]) == nlines, "6.10 lines")
            for v in model["lines"]:
                require(v["trace_vector"][0] == (2-i) % p, "6.10 eigenvalue")
                local = v["local"]
                require([r[0] for r in local] == [q for q in meta["Q"] if q != p], "local primes")
                systems.add(tuple((q,zero,tuple(sorted(pow(h,pow(p,-1,gcd(15,q-1)),q) for h in good)))
                                  for q,_,_,_,_,zero,good in local if q != 751))
                for q,b,c,A,B,zero,good in local:
                    require(A == (b%p+c%p) % p and
                            B == ((b%p)**2+(c%p)**2+5*((b//p)**2+(c//p)**2)-4*q) % p, (p,q))
                    require(zero == int(B == (2+2*q*q)%p and A in ((2+2*q)%p,(-2-2*q)%p)), (p,q))
                    if q == 751:
                        break
                    for n in v["through691"]:
                        require(pow(n, p*((q-1)//gcd(15,q-1)), q) in good if n % q else zero, (p,q,n))
                require(q == 751 and v["through751"] ==
                        [n for n in v["through691"] if (pow(n,50*p,751) in good if n % 751 else zero)],
                        "last sieve prime")
                for q, values in candidates.items():
                    values.update((p,i,j,n) for n in v[f"through{q}"] if n <= 2*10**12)
    require(len(systems) == 250, "distinct systems through 691")
    cubes = {n**3 for n in range(2,13000)}
    fifths = {n**5 for n in range(2,300)}
    for q, values in candidates.items():
        survivors = sorted((p,i,j,n) for p,i,j,n in values
                           if n not in cubes and n not in fifths and (n%3 or i==2))
        require(len(values) == (807 if q == 691 else 806), (q,len(values)))
        require(survivors == ([(11,3,3,304513198781)] if q == 691 else []), "6.11 survivors")
    print("PASS (3,5,p), 6.10 and 6.11: 208 levels, 728 lines, 250 systems and final test at 751.")
    print("PASS (3,5,p) archive comparison: minimum for auxiliary primes through 271.")
    log = z.read("logs/all-primes.log").decode().splitlines()
    coeffs = json.loads(z.read("evidence/P.json"))
    require(len(coeffs) == 291 and coeffs[0] == 1, "degree and leading coefficient")
    value = sum(a*(-5)**i for i,a in enumerate(reversed(coeffs)))
    fact = ast.literal_eval(next(r.removeprefix("full factorization ") for r in log
                                 if r.startswith("full factorization ")))
    require(all(q >= 2 and e >= 1 and all(q%i for i in range(2,isqrt(q)+1))
                for q,e in fact.items()) and prod(q**e for q,e in fact.items()) == abs(value), "P(-5)")
    large = sorted(q for q in fact if q >= 269)
    rows = [r.split(" ", 2) for r in log if re.match(r"^[0-9]+ [0-9]+ ", r)]
    require(len(large) == 19 and [int(t[0]) for t in rows] == large and
            all(int(b) == (8 if int(a) in (431,449) else 4) and json.loads(c)[-1] == 0
                for a,b,c in rows), "6.12 nullity records")
    units = []
    for line in log:
        if not line.startswith("r ") or " determinants " not in line:
            continue
        units.append(int(line.split()[1]))
        a,b,_,g = line.split(" determinants ")[1].split()[:4]
        h = gcd(int(a),int(b))
        require(h == int(g) and h > 0 and h%113 == 0, "determinant gcd")
        for k in range(2,114):
            while h%k == 0:
                h //= k
        require(h == 1, "prime factor larger than 113")
    require(units == [1,2,4,7,8,11,13,14], "6.13 residues")
    print("PASS (3,5,p), 6.12 and 6.13: P(-5), 19 recorded nullity tests and eight determinant gcds.")


def cube_seventh(z):
    bounds = [10**10,10**10,10**6,10**6,1785,379,257,105,65,53,39,25,17,15,13,11,9,7,7,5]
    pairs = [(i,0) for i in range(3)] + [(3,k) for k in range(1,27)]
    slots = set()
    for i,a in pairs:
        slots.update(("co",i,a,k) for k in range(3))
        slots.add(("tame",i,a,"st",0))
        slots.update(("tame",i,a,"ds2",k) for k in range(1,4))
        slots.update(("high" if i == 3 else "ds3",i,a,"ds3",k) for k in range(1,7))
    prefix = "proof-37/"
    rays = json.loads(z.read(prefix+"fermat37/results/ray.json"))
    require([r["p"] for r in rays] == primes(89), "ray indices")
    for r,bound in zip(rays,bounds,strict=True):
        p = r["p"]
        require(min(prod(g) for g in r["forced"].values()) == r["minimum"] > bound, ("ray",p))
        models = json.loads(z.read(prefix+f"certificates/models{p}.json"))
        require(len(models) == 377 and {(m["mode"],*m["key"]) for m in models} == slots, p)
        require(all(m["p"] == p and m["bound"] == bound and "transport" not in m for m in models), p)
        dims = [m["dimension"] for m in models]
        require((sum(d > 0 for d in dims),sum(dims),max(dims)) == (369,81205,432), p)
        filename = "report11W" if p == 11 else f"report{p}"
        report = json.loads(z.read(prefix+f"validation/{filename}.json"))
        s = report["summary"]
        require((s["p"],s["bound"],s["measure"],s["remaining"]) ==
                (p,bound,"W" if p in (11,13) else "w",0), p)
        if p in (11,13):
            paths = [v for m in models for v in m["surviving"]]
            require(Counter(abs(v[0][0]) == 9 for v in paths) == {False:40, True:3 if p == 11 else 7}, p)
            raw = {tuple(t) for g in report["recipes"] for t in g["raw"]}
            require(raw == {(1,0,3*h) for h in range(7)} | {(7**7,0,0)}, p)
    print("PASS (3,7,p), 7.8 and 7.10: 7540 model labels, dimensions and interval summaries.")
    print("PASS (3,7,p) archive comparison: forced products from the ray class calculations.")


def main():
    names = {"proof-23.zip","proof-34.zip","proof-35.zip","extra-35.zip","proof-37.zip"}
    for name in sorted(names):
        with ZipFile(ROOT/name) as z:
            require(len(z.namelist()) == len(set(z.namelist())), ("duplicate entry", name))
            require(z.testzip() is None, ("unreadable entry", name))
    for sig, check in [(23,square_cube), (34,cube_fourth)]:
        with ZipFile(ROOT/f"proof-{sig}.zip") as z:
            check(z)
    with ZipFile(ROOT/"proof-35.zip") as z, ZipFile(ROOT/"extra-35.zip") as extra:
        cube_fifth(z,extra)
    with ZipFile(ROOT/"proof-37.zip") as z:
        cube_seventh(z)
    print("Record checks only. No exhaustive interval or operator calculation was repeated.")


if __name__ == "__main__":
    main()
