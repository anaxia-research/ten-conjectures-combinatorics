import os, sys, pickle; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from f2x import *
d=pickle.load(open(os.path.join(HERE,'e1g.pkl'),'rb'))
Dl=d['Dl']; Gb=[c%2 for c in d['Gam']]
L=len(Dl)-20
R0n,R0d,R1n,R1d=pickle.load(open(os.path.join(HERE,'e1R.pkl'),'rb'))
def ser(fr):
    v,c=fr.series(L+10)
    assert v>=0
    return ([0]*v+c)[:L]
def m2(a,b):
    r=[0]*L
    for i in range(L):
        if a[i]:
            for j in range(L-i):
                if b[j]: r[i+j]^=1
    return r
R0=ser(F(R0n,R0d)); R1=ser(F(R1n,R1d))
rhs=[u^v for u,v in zip(R0,m2(R1,Gb[:L]))]
lhs=[0]*L
for i in range(L):
    s=Dl[i]^(Dl[i-1] if i>=1 else 0)
    if i>=3 and (i-3)%2==0: s^=Dl[(i-3)//2]
    lhs[i]=s
print('Delta equation holds to',L,':',lhs==rhs)
