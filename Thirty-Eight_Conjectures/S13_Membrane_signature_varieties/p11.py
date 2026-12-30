import numpy as np
from math import comb
def s(d,m): return comb(m,2) if m<=d else d*m-comb(d+1,2)
def T(m): return np.triu(np.ones((m,m)),1)+0.5*np.eye(m)
rng=np.random.default_rng(0); bad=0
for d in range(1,6):
  for m in range(1,d+3):
    for n in range(1,m+1):
      N1=np.kron(T(m),T(n)); N2=np.kron(T(m),T(n).T); p=m*n
      A=rng.standard_normal((d,p))
      cols=[]
      for i in range(d):
        for j in range(p):
          E=np.zeros((d,p));E[i,j]=1
          cols.append(np.concatenate([(E@N1@A.T+A@N1@E.T).ravel(),(E@N2@A.T+A@N2@E.T).ravel()]))
      r=np.linalg.matrix_rank(np.array(cols).T,tol=1e-8)
      f=d*m*n-s(d,m)-s(d,n)-s(d,(m-1)*(n-1))
      if r!=f: bad+=1; print('BAD',d,m,n,r,f)
print('bad',bad)
