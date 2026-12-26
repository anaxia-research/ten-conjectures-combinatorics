# k=3 for cylinders and grids: signed counts of D_3 for larger sizes, by enumerating sets with alpha<=2 directly
from math import comb
from functools import lru_cache
def adjg(n,m,cyc):
    N=n*m;adj=[0]*N
    def e(a,b): adj[a]|=1<<b;adj[b]|=1<<a
    for i in range(n):
        for j in range(m):
            if j+1<m:e(i*m+j,i*m+j+1)
            if i+1<n:e(i*m+j,i*m+m+j)
            elif cyc:e(i*m+j,j)
    return adj
def has(s,k,adj):
    if k==0:return True
    if bin(s).count('1')<k:return False
    b=s.bit_length()-1;r=s^(1<<b)
    return has(r&~adj[b],k-1,adj) or has(r,k,adj)
def b3(n,m,cyc):
    adj=adjg(n,m,cyc);lev=[0];tot=0
    while lev:
        tot+=sum(1-2*(bin(f).count('1')&1) for f in lev);nx=[]
        for f in lev:
            for v in range(f.bit_length(),n*m):
                g=f|1<<v
                if not has(g,3,adj):nx.append(g)
        lev=nx
    return tot
ok=True
for n in range(4,10):
    for m in range(2,7):
        M=n*(m-1);p=1+M+comb(M,2)-(m if n in(4,5) else 0);b=b3(n,m,True);q=b3(n,m,False);ok&=(b==p and q==comb((n-1)*(m-1),2))
        if b!=p or q!=comb((n-1)*(m-1),2):print("MISMATCH",n,m,b,p,q)
print("cylinder and grid k=3 counts, 4<=n<=9, 2<=m<=6:", "all agree" if ok else "FAIL")
