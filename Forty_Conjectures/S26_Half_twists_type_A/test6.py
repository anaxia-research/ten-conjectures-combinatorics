import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gar import *
def gens(n,word): return [s(n,i-1) for i in word]
for n in range(4,12):
  m=n+1
  for i in range(2,n-1):
    d=1+(2*i==n)+(2*i==n-1)+(2*i==n+1); N=12//d
    x=normalize(m,gens(m,[i,n]))[0]; y=halftwist(m,1,n); D=halftwist(m,1,m)
    A=normalize(m,[x,y]*(N//2)); B=normalize(m,[y,x]*(N//2))
    mn=None
    for M in range(2,13):
      fa=[x if t%2==0 else y for t in range(M)]; fb=[y if t%2==0 else x for t in range(M)]
      if normalize(m,fa)==normalize(m,fb): mn=M;break
    print(n,i,'N',N,A==B,'min',mn,'#D',sum(1 for f in A if f==D),'rest',[f for f in A if f!=D])
