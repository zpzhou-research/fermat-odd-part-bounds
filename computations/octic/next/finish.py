from collections import Counter
from math import isqrt, gcd
from sys import argv

def disc(a):
    # determinant of the trace matrix via exact fraction-free elimination.
    tr=[8]
    for m in range(1,15):
        t = -sum(a[j]*tr[m-j] for j in range(1,min(m,9)))
        if m<=8:t-= m*a[m]
        tr.append(t)
    M=[tr[j:j+8] for j in range(8)]
    sign=d=1
    for j in range(7):
        if not M[j][j]:
            row=next((i for i in range(j+1,8) if M[i][j]),None)
            if row is None:return 0
            M[j],M[row]=M[row],M[j]
            sign=-sign
        v=M[j][j]
        for i in range(j+1,8):
            for k in range(j+1,8):
                M[i][k],r=divmod(M[i][k]*v-M[i][j]*M[j][k],d)
                assert not r
        d=v
    return sign*M[7][7]

from math import comb
from itertools import product




def value(x,p):
    assert x
    n=0
    while x%p==0:
        x//=p
        n+=1
    return n

def polygon(a,q,r):
    t=[sum(a[8-j]*comb(j,k)*r**(j-k) for j in range(k,9)) for k in range(9)]
    if not t[0]:
        return [(9,1)]  # a rational root is impossible for a generator
    l=[]
    for k,y in enumerate(t):
        if not y:continue
        v=value(y,q)
        while len(l)>=2:
            i,b=l[-2]
            j,c=l[-1]
            if (v-c)*(j-i)>(c-b)*(k-j):break
            l.pop()
        l.append((k,v))
    return [(j-i,b-c) for (i,b),(j,c) in zip(l,l[1:]) if b>c]

def ok(a,p,types):
    pieces=[]
    for r in range(p):
        if sum(k*r**(8-j) for j,k in enumerate(a))%p==0:
            pieces+=polygon(a,p,r)
    if sum(n for n,k in pieces)!=8: return False
    def assign(P,i):
        if i==len(pieces):return not P
        n,k=pieces[i]
        for flags in product((False,True),repeat=len(P)):
            sel=[e for e,d in zip(P,flags) if d]
            if sum(sel)!=n:continue
            if any(k*e%n for e in sel):continue
            if assign([e for e,d in zip(P,flags) if not d],i+1):return True
        return False
    return any(assign(P,0) for P in types)

def inspect(a,b,c,t):
    X=[1]+t
    if not ok(X,5,[(2,6),(1,7),(1,2,5)] if b==6 else [(1,1,2,4)]):return 5
    if not ok(X,7,[(1,7),(8,)] if c==7 else [(1,2,5),(1,1,6)]):return 7
    if a==6 and not ok(X,2,[(3,5)]):return 2
    if a==0:
        for r in (0,1):
            if any(k%n for n,k in polygon(X,2,r)):return 2
    for r in range(3):
        if any(k%n for n,k in polygon(X,3,r)):return 3
    return 0
def prime_divisors(n):
    p=2
    while p*p<=n:
        if n%p==0:
            yield p
            while n%p==0: n//=p
        p+=1
    if n>1: yield n

def mul(u,v,t):
    # Element vectors low to high. P = X^8 + t[0] X^7 + ... + t[7].
    y=[0]*15
    for i,f in enumerate(u):
        for j,g in enumerate(v):
            y[i+j]+=f*g
    for d in range(14,7,-1):
        for i,g in enumerate(t):
            y[d-1-i]-=y[d]*g
    return y[:8]

def unramified_test(a,t,I):
    tr=[8]
    for j in range(1,8):
        tr.append(-sum(t[i-1]*tr[j-i] for i in range(1,j))-j*t[j-1])
    for p in prime_divisors(I):
        if p in (5,7) or (p==2 and a):continue
        def modmul(f,g):
            return [x%p for x in mul(f,g,t)]
        # Find h with h^8 = 0 in F_p[X]/P. Any such h suffices.
        # 840 is a multiple of the degree of every irreducible factor.
        for m in (1,2,3,4,5,6,7,8,12,24,60,840):
            h=[1]
            b=[0,1]
            n=p**m
            while n:
                if n%2: h=modmul(h,b)
                b=modmul(b,b)
                n//=2
            h[1]-=1
            z=h
            for _ in range(3):z=modmul(z,z)
            if any(z):continue
            y=[1]
            for j in range(1,9):
                y=mul(y,h,t)
                if sum(x*z for x,z in zip(tr,y))%p**j:
                    return p
            break
    return 0

def small_factor(v):
    # Find an explicit cubic factor by trial division. Cases with no
    # such witness are never excluded by this search.
    pos=sum([1]+v)
    neg=sum(y*(-1)**k for k,y in enumerate([1]+v))
    for C in range(-50,51):
        if not C or v[-1]%C: continue
        for A in range(-10,11):
            for B in range(-24,25):
                u=1+A+B+C
                w=-1+A-B+C
                if not u or not w or pos%u or neg%w: continue
                r=[1]+v
                for k in range(6):
                    for j,d in enumerate((A,B,C),1):
                        r[k+j]-=d*r[k]
                if not any(r[-3:]): return True
    return False

def index_from_slopes(v, p):
    """Return the index valuation if every edge forces a single component."""
    result = 0
    degree = 0
    for u in range(p):
        # Any lift of u represents exactly the same cluster. Try all
        # second digits to find slopes with full denominators.
        for lift in range(u, p*p, p):
            sides = polygon([1]+v, p, lift)
            if all(gcd(n,r)==1 for n,r in sides):
                break
        else:
            return None
        for j, (n, r) in enumerate(sides):
            degree += n
            result += (n-1)*(r-1)//2
            # Each earlier edge at u has a different slope. Its cross term
            # is the valuation of the resultant of the two local factors.
            for m, s in sides[:j]:
                result += min(n*s, m*r)
    return result if degree == 8 else None


def index_contradiction(v, I):
    for p in (7,5,2):
        actual = index_from_slopes(v,p)
        if actual is not None and actual != value(I,p):
            return p
    return None


def check(filename):
    counts=Counter()
    with open(filename) as rows:
        for line in rows:
            a,b,c,*v=map(int,line.split())
            assert len(v)==8
            D=-2**a*5**b*7**c
            counts['total']+=1
            T=disc([1]+v)
            if T>=0 or T%D or isqrt(T//D)**2!=T//D:continue
            counts['index']+=1
            if any(sum(x*r**(8-j) for j,x in enumerate([1]+v))==0 for r in range(-12,13)):continue
            if inspect(a,b,c,v): continue
            counts['local']+=1
            if unramified_test(a,v,isqrt(T//D)):continue
            if small_factor(v):
                counts['cubic']+=1
                continue
            p = index_contradiction(v,isqrt(T//D))
            if p is not None:
                counts['slope at ' + str(p)] += 1
                continue
            counts['unresolved']+=1
            print("UNRESOLVED",line.strip())
    print(counts,flush=True)
    return tuple(counts[k] for k in ['total','index','local','unresolved'])

if __name__=='__main__':
    for name in argv[1:]:
        if check(name)[-1]:
            raise SystemExit("Unresolved candidates")
