import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gard import *
# paper labelling for D_{n+1}: path 1..n-1, leaves n,n+1 at n-1.
def tomine(n,i):
    if i<=n-1: return n+1-i
    return 0 if i==n else 1
def alt(m,X,Y,N): return normalize(m,[X if t%2==0 else Y for t in range(N)])
for n in range(3,14):
    m=n+1
    for k in (1,3):
        if n%2==1:
            J1={i for i in range(1,n+1) if i%4!=0}
            J2={i for i in range(k,n) if i%4!=2}|{n+1}; N=n+1
        else:
            if n<4: continue
            s=(-1)**(n//2)
            J1={i for i in range(1,n-2+s+1) if i%4!=0}|{n+1}
            J2={i for i in range(k,n-2-s+1) if i%4!=2}|{n}; N=2*n
        X=longest(m,sorted(tomine(n,i) for i in J1)); Y=longest(m,sorted(tomine(n,i) for i in J2))
        ok=alt(m,X,Y,N)==alt(m,Y,X,N)
        mn=None
        for M in range(2,N+1):
            if alt(m,X,Y,M)==alt(m,Y,X,M): mn=M;break
        print(n,k,sorted(J1),sorted(J2),'N',N,ok,'min',mn,flush=True)
