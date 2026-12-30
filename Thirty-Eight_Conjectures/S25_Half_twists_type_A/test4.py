import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gar import *
def gens(n,word): return [s(n,i-1) for i in word]
ok1=ok2=True
for n in range(2,9):
    D=halftwist(n,1,n); delta=gens(n,range(1,n))
    for r in range(0,n+1):
        lhs=normalize(n,delta*r+[halftwist(n,1,n-r)] if n-r>=1 else delta*r)
        c1=normalize(n,[D,halftwist(n,1,r)]) if r>=1 else normalize(n,[D])
        c2=normalize(n,[D,halftwist(n,n-r+1,n)]) if r>=1 else normalize(n,[D])
        if lhs!=c1: ok1=False
        if lhs!=c2: ok2=False
print('delta^r Delta[1,n-r] = Delta Delta[1,r]:',ok1,'  = Delta Delta[n-r+1,n]:',ok2)
# main identity XY = delta^r C for all l,r,rho with r>=0
bad=[]
for n in range(2,10):
  D=halftwist(n,1,n); delta=gens(n,range(1,n))
  for l in range(0,n+1):
    for rho in range(0,n+1-l):
      r=n-l-rho; p=l+r; q=l+1; d=l+rho
      X=halftwist(n,1,p) if p>=1 else tuple(range(n)); Y=halftwist(n,q,n) if q<=n else tuple(range(n))
      C=[halftwist(n,1,l) if l>=1 else tuple(range(n)), halftwist(n,l+1,d) if d>=l+1 else tuple(range(n))]
      if normalize(n,[X,Y])!=normalize(n,delta*r+C): bad.append((n,l,r,rho))
print('XY = delta^r C failures:',bad[:10],len(bad))
