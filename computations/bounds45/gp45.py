"""Independent verifier of the finite parts of 7.5, 7.8 and 7.9, wider historical grid of v10.

Use verify.py gp45 ... .  The engine never reads an archived class order,
representative, interval, witness, sieve result, or candidate list.
"""
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt, prod
from pathlib import Path
import hashlib
import json
import os
import subprocess

ENGINE = Path(__file__).with_suffix(".gp")
# These are output bounds only. They never alter generation or screening.
EXCEPTIONS = {-399,-227,-31,13,17,33,113,257,259,499}
POWERS = {1:21,3:23,7:7,9:29,11:11,13:13,17:17,19:19}

def require(ok, msg):
    if not ok:
        raise ArithmeticError(str(msg))

def prime(p):
    return p >= 2 and all(p % d for d in range(2,isqrt(p)+1))

def split(w):
    """Small factorization, to avoid any dependence on GP's core or ispower."""
    q, data = 2, {}
    while q*q <= w:
        while w % q == 0:
            data[q]=data.get(q,0)+1
            w //= q
        q += 1
    if w>1:
        data[w]=1
    return data

def grid(w):
    require(1<=w<=1029 and w%2==1,"odd part")
    out=[]
    for sign in (-1,1):
        for residue,rho in POWERS.items():
            if w>499 and not (rho==11 and (sign<0 or w<=737)
                          or rho==13 and (sign<0 or w<=999)):
                continue
            p0=next(p for p in range(11,48) if p%20==residue and prime(p))
            require(7<=rho<=p0 and rho%20==residue,"rho")
            # a=2..21 has ap>=20 and covers every class exactly once.
            vals={a*p0 if a*p0<20 else 20+a*p0%20 for a in range(22)}
            require(vals=={0,*range(20,40)}|({p0} if p0<20 else set()),"j coverage")
            out.extend([sign*w,rho,j] for j in sorted(vals))
    return out

def jobs(root):
    tasks=list(range(1,1030,2))
    sizes=Counter()
    for w in tasks:
        for s,r,j in grid(w):
            sizes["extra" if r==11 and s>=727 else "base"]+=1
    require(sizes=={"base":105646,"extra":132},sizes)
    return tasks

@lru_cache(maxsize=2048)
def table(m,h):
    # Expand (r + s*sqrt(d))^5 by multiplication with (s*sqrt(d))^2=h.
    sq={r*r%m for r in range(m)}
    vals=set()
    for r in range(m):
        a,b=1,0
        for _ in range(5):
            a,b=(a*r+b*h)%m,(a+b*r)%m
        if a in sq:
            vals.add(b)
    return vals

def trivial(w):
    """A direct representative for p and a, with no interval bookkeeping."""
    count=Counter()
    for k in range(2,isqrt(w)+1):
        w1,rem=divmod(w,k*k)
        if rem or gcd(k,w1)!=1 or any(q%5 not in (1,4) for q in split(k)):
            continue
        c=gcd(5,w)
        mods=[m for m in (32,3,7,11,13,17,25,31,41,61,241)
              if m!=25 or c==1]
        for p in range(241,481):
            if gcd(p,240)>1:
                continue
            for e,sign in [(1,1),(-1,1),(-1,-1)]:
                formulas=[(m,e*pow(w1,p,m)*pow(c,-2,m)%m,sign*c*pow(k,p,m)%m)
                          for m in mods]
                for a in range(241):
                    for m,b,f in formulas:
                        if f not in table(m,b*pow(2,a*p,m)%m):
                            count[m]+=1
                            break
                    else:
                        raise ArithmeticError(("7.5 survivor",w,k,p,e,sign,a))
    return {str(m):n for m,n in sorted(count.items())}

def check_field(info,w):
    k,r,ev,disc,h,cyc,rank,tor,counts=info
    require(k in (4,5) and ev in (0,1) and h==prod(cyc) and all(t>1 for t in cyc), info)
    if k==5:
        require(r!=1 and rank==int(r>0) and gcd(tor,5)==1,info)
        require(disc==(r if r%4==1 else 4*r),info)
        require(len(counts)==1+2*ev,info)
    else:
        require(ev==0 and rank==2 and tor==2 and disc>0,info)
        require(r in [w<<i for i in range(5)],info)
        # For a 5-adic unit a, x^5-a splits into degree 1 and 4 factors
        # exactly when a^4=1 (mod 25).
        require(len(counts)==1+int(pow(r,4,25)==1),info)
    for tag,(a,num,before,after) in enumerate(counts):
        require(len(a)==len(cyc) and (tag or not any(a)),info)
        ds=[gcd(k,n) for n in cyc]
        expected=prod(ds) if all(x%d==0 for x,d in zip(a,ds)) else 0
        require(num==expected and before==num*k**rank-(k==5 and tag==0),info)
        require(0<=after<=before,info)
    return (k,r,ev),sum(v[-1] for v in counts)

def parse(w,keys,raw):
    lines=raw.splitlines()
    require(lines and lines[0].startswith("VERSION "),raw[-1500:])
    ver=json.loads(lines[0][8:])
    require(ver>=[2,19,1],"PARI 2.19.1 or newer required")
    require(lines[-1].startswith("END ") and json.loads(lines[-1][4:])==[w,len(keys)],raw[-1500:])
    fields,seen,rows={},set(),[]
    fac=split(w)
    for line in lines[1:-1]:
        label,contents=line.split(" ",1)
        item=json.loads(contents)
        if label=="FIELD":
            key,n=check_field(item,w)
            require(key not in fields,key)
            fields[key]=n
            continue
        require(label=="ROW" and len(rows)<len(keys),line)
        key,stage,*data=item
        require(key==keys[len(rows)],("row mismatch",item))
        rows.append(item)
        s,r,j=key
        fifth=j%5==0 and all(v%5==0 for v in fac.values())
        square=s>0 and j%2==0 and isqrt(w)**2==w
        if fifth or square:
            require(stage==(1 if fifth else 2) and not data,item)
            continue
        d=(1 if s>0 else -1)*(2 if j%2 else 1)*prod(q for q,v in fac.items() if v%2)
        lid=(5,d,int(j==0 and pow(s,r,16)==1))
        require(lid in fields,lid)
        seen.add(lid)
        if stage in (3,4):
            require(not data and (stage==3 or r==13 and s>=727),item)
            continue
        require(stage==5,item)
        m,vl,uk,events,left=data
        nv,nu=len(vl),len(uk)
        kid=(4,m,0)
        require(m==w<<((j*pow(r,-1,5))%5) and kid in fields,item)
        seen.add(kid)
        require(1<=nv<=fields[lid] and 0<=nu<=fields[kid],item)
        require(nv*nu==len(events) and len(left)==events.count(0),item)
        require(len({json.dumps(x) for x in vl})==nv and len({json.dumps(x) for x in uk})==nu,item)
        require(left==[[uk[i//nv],vl[i%nv]] for i,q in enumerate(events) if q==0],item)
        for q in set(events):
            require(q==0 or (q==5 and w%5) or
                    (q<=2500 and prime(q) and gcd(q,10*w)==1),item)
        if left:
            require(s in EXCEPTIONS and r==21 and j==0,
                    ("unexpected survivor",item))
    require(len(rows)==len(keys) and seen==set(fields),("coverage",w,len(rows)))
    return {"version":ver,"fields":len(fields),"survivors":[v for v in rows if v[1]==5 and v[-1]],
            "stages":{str(k):v for k,v in Counter(row[1] for row in rows).items()}}

def run(root,task):
    return run_rows(task,grid(task))

def run_rows(w,keys):
    # A single multiline GP block keeps lines short on Windows stdin.
    code=ENGINE.read_text(encoding="ascii")
    grid_literal=",\n".join(json.dumps(k) for k in keys)
    entry=("\n{\niferr(recompute("+str(w)+", [\n"+grid_literal+
           "\n]),e,print(\"ERROR \",e);quit(1));quit(0);\n}\n")
    args=[os.environ.get("GP","gp"),"-fq","-s",os.environ.get("GP45_STACK","192M")]
    stdin=(code+entry).encode("ascii")
    proc=subprocess.run(args,input=stdin,capture_output=True,
                        timeout=int(os.environ.get("GP45_TIMEOUT","7200")))
    raw=proc.stdout.decode("utf-8",errors="replace")
    errors=proc.stderr.decode("utf-8",errors="replace").strip()
    if proc.returncode or errors:
        raise RuntimeError(("GP failure",proc.returncode,errors[-2500:],raw[-1200:]))
    return {"w":w,"raw":raw,"parsed":parse(w,keys,raw),"trivial":trivial(w),
            "process":{"args":args,"returncode":proc.returncode,"stderr":errors,
                       "stdin_sha256":hashlib.sha256(stdin).hexdigest(),
                       "certification":"bnfcertify(B)==1"}}

def finish(root,results):
    require([r["w"] for r in results]==jobs(root),"incomplete odd-part grid")
    cnt=Counter()
    survivors=[]
    ntrivial=0
    nfields=0
    for obj in results:
        w=obj["w"]
        stats=parse(w,grid(w),obj["raw"])
        require(stats==obj["parsed"],("saved row mismatch",w))
        cnt.update(stats["stages"])
        nfields+=stats["fields"]
        survivors.extend(stats["survivors"])
        ntrivial+=sum(obj["trivial"].values())
    require(ntrivial==323904 and sum(cnt.values())==105778 and cnt["1"]==160
            and cnt["2"]==1032,(ntrivial,cnt))
    return {"7.5":ntrivial,"v10_7.8_and_7.9":dict(cnt),"field_runs":nfields,
            "surviving_rows":survivors,
            "scope":"Numerical exclusions only; uses local unit normalization at good primes, so counts may be smaller."}
