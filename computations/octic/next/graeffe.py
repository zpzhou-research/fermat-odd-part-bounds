"""Exact constants for the derivative and root-squaring inequalities."""
from fractions import Fraction as Q
from math import comb
from tables import root

def build(a,b,c,path="graeffe.dat",cutoff=None):
    S=Q(1+root(10**28*8*2**a*5**b*7**c,7),10000)
    if cutoff: S=Q(cutoff)
    with open(path,"w") as f:
        print(a,b,c,file=f)
        for n in range(4,9):
            scale2=S*(n-1)/56
            transform=[root((Q(comb(n,j),comb(8,j))*2**51)**2/scale2**j,2) for j in range(n+1)]
            print(*transform,file=f)
            # All centered coefficients have absolute value below 10000.
            E=[Q(1,2**35)+Q(10000,2**51)]*(n+1)
            B=[Q(comb(n,j)) for j in range(n+1)]
            for m in (1,2,4,8):
                bits=35 if m<8 else 25
                E=[Q(1,2**bits)+sum(E[k]*(2*B[2*j-k]+E[2*j-k])
                           for k in range(max(0,2*j-n),min(2*j,n)+1))
                           for j in range(n+1)]
                B=[max(comb(i,j)*Q(n,i)**(m*j) for i in range(max(j,1),n+1))
                           for j in range(n+1)]
                H=[1+int((b+e)*2**bits) for b,e in zip(B,E)]
                assert max(H)<2**60
                print(*H,file=f)
if __name__=='__main__':
    build(6,6,7)
