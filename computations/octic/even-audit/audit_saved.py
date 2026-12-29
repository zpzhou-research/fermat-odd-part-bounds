"""Independent terminal check of the archived (6,6,7) rows with PARI/GP.

Usage: python3 -B audit_saved.py /path/to/computations/octic [gp]
This only rechecks saved rows. It does not generate later coefficients.
"""

from pathlib import Path
from zipfile import ZipFile
from subprocess import run
import sys

if not __debug__:
    raise SystemExit("Run without -O.")
root = Path(sys.argv[1])
gp = sys.argv[2] if len(sys.argv) > 2 else "gp"
script = r"""
print("GP ",version());
D=-2^6*5^6*7^7;
shape(K,p)=my(B=idealprimedec(K,p));vecsort(vector(#B,j,[B[j].e,B[j].f]));
{batch(v)=
  for(i=1,#v,
    my(P=Pol(v[i]),d=poldisc(P)/D,K,s);
    n++;
    if(d<=0||denominator(d)!=1||!issquare(d),next);
    h++;
    if(!polisirreducible(P),next);
    r++;
    if(nfdisc(P)!=D,next);
    a++; K=nfinit(P); s=vector(3,l,shape(K,[2,5,7][l]));
    print("field ",P,"  ",s);
    if(s[1]!=[[3,1],[5,1]],next);
    if(!setsearch(Set([[[1,1],[7,1]],[[2,1],[6,1]],[[1,1],[2,1],[5,1]]]),s[2]),next);
    if(!setsearch(Set([[[1,1],[7,1]],[[8,1]]]),s[3]),next);
    jn++
  )
};
"""
commands = [script]
print(
    "Columns per trace: t, rows, square quotient, irreducible, field discriminant, local shapes",
    flush=True,
)
with ZipFile(root / "next" / "full.zip") as archive:
    for t, expected in enumerate((14, 41, 26, 53, 22)):
        commands.append("n=0;h=0;r=0;a=0;jn=0;")
        files = sorted(
            name
            for name in archive.namelist()
            if name.startswith(f"t{t}/")
            and name.endswith(".txt")
            and not name.endswith("/prefixes.txt")
        )
        assert len(files) == expected
        for name in files:
            rows = []
            prefix = tuple(map(int, Path(name).stem.split("_")))
            for line in archive.read(name).splitlines():
                row = tuple(map(int, line.split()))
                assert len(row) == 11 and row[:6] == (6, 6, 7, t, *prefix)
                rows.append("[" + ",".join(map(str, (1, *row[3:]))) + "]")
                if len(rows) == 350:
                    commands.append(f"batch([{','.join(rows)}]);")
                    rows = []
            if rows:
                commands.append(f"batch([{','.join(rows)}]);")
        commands.append(f"print([{t},n,h,r,a,jn]);")
commands.append('print("END");')
proc = run(
    [gp, "-fq", "-s", "256M"],
    input="\n".join(commands) + "\n",
    text=True,
    capture_output=True,
    check=True,
)
print(proc.stdout, end="")
if proc.stderr or not proc.stdout.endswith("END\n"):
    raise RuntimeError(proc.stderr[:1500])
actual = [
    tuple(map(int, v[1:-1].split(",")))
    for v in proc.stdout.splitlines()
    if v.startswith("[")
]
assert len(actual) == 5
assert actual == [
    (0, 24742, 382, 328, 0, 0),
    (1, 84302, 754, 466, 0, 0),
    (2, 65353, 1243, 581, 0, 0),
    (3, 85426, 846, 585, 0, 0),
    (4, 61920, 1178, 722, 0, 0),
]
print("Totals:", *[sum(col) for col in list(zip(*actual))[1:]])
print("PASS independent terminal check of archived rows only.")
