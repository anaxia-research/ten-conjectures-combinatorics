import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gar import *
def alt(n,X,Y,N):
    fs=[]
    for k in range(N): fs.append(X if k%2==0 else Y)
    return normalize(n,fs)
def check(n,a,b,N):
    X=halftwist(n,1,a+1); Y=halftwist(n,b,n)
    return alt(n,X,Y,N)==alt(n,Y,X,N)
res=[]
for n in range(4,11):
  for a in range(2,n-1):
    for b in range(1,a+1):
      cases=[]
      den=n+b-a-2
      if den>0 and (2*n)%den==0 and (2*n//den)%2==0: cases.append(('i',2*n//den))
      if a+b==n and (b-1)>0 and n%(b-1)==0 and (n//(b-1))%2==1 and n//(b-1)>=3: cases.append(('ii',n//(b-1)))
      if a+1==2*(b-1) and a+b<n: cases.append(('iii',6))
      for c,N in cases:
        ok=check(n,a,b,N)
        # minimal N
        mn=None
        for M in range(2,2*N+3):
          if check(n,a,b,M): mn=M;break
        res.append((n,a,b,c,N,ok,mn))
for r in res: print(r)
