"""Input tables for the primitive octic Hunter search. Only built-in modules."""
from itertools import product
from fractions import Fraction as Q

from functools import lru_cache

def root(x,n):
    lo,hi=0,1
    while hi**n<=x:
        hi*=2
    while lo+1<hi:
        m=(lo+hi)//2
        if m**n<=x: lo=m
        else: hi=m
    return lo

def bounds(a,b,c,t,cutoff=None):
    S=Q(1+root(10**28*8*2**a*5**b*7**c,7),10000)
    if cutoff: S=Q(cutoff)
    caps=[1,t];W=[]
    for k in range(2,8):
        R=S*(8-k)/(8*k)
        total=(R+S/8)**8
        W.append([int(10**10*R**(8-j)/total) for j in range(9)])
        u=1+root(total/R**(8-k),2)
        if k==2: u=min(u,1+int(S/2))
        if k==3: u=min(u,1+root(S**3,2)//3)
        caps.append(u)
    caps.append(1+int((S/8)**4))
    return caps,W
def mul(A,B,m):
    C=[0]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        for j,y in enumerate(B): C[i+j]=(C[i+j]+x*y)%m
    return tuple(C)

def prod(sets,m):
    s={(1,)}
    for t in sets: s={mul(x,y,m) for x in s for y in t}
    return s

def power(x,n,p):
    z=(1,)
    for _ in range(n): z=mul(z,x,p)
    return z

def divides(A,B,p):
    q=list(A)
    for i in range(len(A)-len(B)+1):
        u=q[i]
        for j,b in enumerate(B): q[i+j]=(q[i+j]-u*b)%p
    return not any(q)

@lru_cache(None)
def unramified(p,n):
    polys=set()
    for d in range(1,n+1):
        if n%d:continue
        for t in product(range(p),repeat=d):
            f=(1,)+t
            if not any(divides(f,(1,)+v,p) for k in range(1,d//2+1)
                       for v in product(range(p),repeat=k)):
                polys.add(power(f,n//d,p))
    return polys

def ramified(p,types):
    return set.union(*(prod([{power((1,u),e,p) for u in range(p)} for e in typ],p)
                       for typ in types))

def ring_char(x):
    # Algebra Z[T]/(T^n-2), degrees n=3 or n=5. Use exact Newton identities.
    n=len(x)
    s=[n]
    z=[1]+[0]*(n-1)
    q=[1]
    for i in range(1,n+1):
        w=[0]*n
        for j in range(n):
            for k in range(n):
                w[(j+k)%n]+=z[j]*x[k]*(1+(j+k>=n))
        z=w
        s.append(n*z[0])
        h=-sum(s[j]*q[i-j] for j in range(1,i+1))
        assert h%i==0
        q.append(h//i)
    return tuple(v%8 for v in q)

def save(file,polys):
    print(file,len(polys),flush=True)
    with open(file+'.dat','w') as f:
        for q in sorted(polys): print(*q[1:],file=f)


def make_tables():
    types = [(1,3,4),(8,),(1,1,6),(1,2,5)]
    save("m3",set.union(*(prod([unramified(3,d) for d in typ],3) for typ in types)))
    save("b6",ramified(5,[(1,2,5),(2,6),(1,7)]))
    save("c7",ramified(7,[(1,7),(8,)]))
    save("m8",prod([{ring_char(x) for x in product(range(8),repeat=n)} for n in (3,5)],8))


if __name__=="__main__":
    make_tables()
