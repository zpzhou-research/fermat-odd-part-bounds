"""Check the old and integral representatives on GP 2.19.1."""
from collections import Counter
import subprocess

from verifier.bundle import decode
from verifier.arithmetic import require

# Only this diagnostic also tests h itself. The full replay always uses h*d^k.
PROBE = r"""
ck4=0;ck5=0;
probe(B,P,h,k)={
  my(ok=checkedpower(B,P,h,k));
  if(denominator(nfalgtobasis(B,h))!=1,
    if(k==4,ck4++,ck5++);
    need(ok==nfislocalpower(B,P,h,k),"local power mismatch"));
  ok
};
"""


def compare(exe, source, orders, old):
    # Wrap just the call sites, not the definition in power.gp.
    require(source.count("checkedpower(B,P[") == 2, "unrecognised call sites")
    code = source.replace("checkedpower(B,P[", "probe(B,P[") + PROBE
    calls, expected = [], []
    for w, transcript in old.items():
        for row in transcript:
            if row.startswith("L "):
                d, even_y, _, _ = decode(row[2:])
                require(type(d) is int and even_y in (0, 1), "invalid quadratic data")
                # Only the two nontrivial defect ideals at 2 can introduce
                # denominators. These ideals occur only for even Y.
                if even_y:
                    calls.append(f"quad({d},{w},1);")
                    expected.append(row)
            # A quintic local test at q|w requires 5 | v_q(w).
            # For odd w < 5000 this implies 3^5 | w or 5^5 | w.
            if w % 243 and w % 3125:
                continue
            if row.startswith("REUSE "):
                m, rep, disc, order = decode(row[6:])
                require(all(type(v) is int for v in (m, rep, disc, order))
                        and (rep, disc, order) == orders[w][m], "wrong quintic order")
                calls.append(f"mapput(orders,{m},[{rep},{disc},{order}]);quint({m},{w});")
                expected.append(row)
            elif row.startswith("K "):
                expected.append(row)
    counts = Counter(row.split()[0] for row in expected)
    require(counts == Counter(L=608, REUSE=9, K=9), "wrong selection")
    code += "\n{\n" + "\n".join(calls) + "\nprint([ck4,ck5]);\n}\n"
    run = subprocess.run([exe, "-fq", "-s", "192M"], input=code, text=True,
                         capture_output=True, check=True)
    require(not run.stderr.strip(), run.stderr[-700:])
    lines = run.stdout.splitlines()
    require(lines[:-1] == expected, "local-power summaries do not match")
    require(decode(lines[-1]) == [128, 6728], "nonintegral call count mismatch")
    print("Nonintegral calls compared on GP 2.19.1: 128 fourth and 6728 fifth powers.")
    print("POWER_CHECK_PASS. 608 L, 9 REUSE and 9 K rows agree with the archive.")
