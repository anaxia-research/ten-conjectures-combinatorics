import os
# Han conj:G1 : b=3, rho == 1-2x^2+2x^3+2x^5 mod 9, f=G: nu3(H_n)=[n=4,6 mod 9]+2[n=5 mod 9]
import sys
sys.setrecursionlimit(100000)
p=3
rho=[1,0,-2,2,0,2]; r=len(rho)-1
MOD=9
# ---- G mod 9 ----
def mahler3(rho,L,mod):
    G=[0]*L; G[0]=1; k=1
    while k<L:
        new=[0]*L
        for i in range(L):
            if G[i]==0: continue
            for d,c in enumerate(rho):
                j=i+d*k
                if j>=L: break
                new[j]=(new[j]+G[i]*c)%mod
        G=new; k*=3
    return G
LG=4000
a=mahler3(rho,LG,MOD)
# ---- F3[z] polys: lists low->high ----
def trim(f):
    f=[c%p for c in f]
    while f and f[-1]==0: f.pop()
    return f
def padd(f,g):
    n=max(len(f),len(g)); return trim([(f[i] if i<len(f) else 0)+(g[i] if i<len(g) else 0) for i in range(n)])
def psc(f,c): return trim([c*x for x in f])
def pmul(f,g):
    if not f or not g: return []
    r_=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        if x:
            for j,y in enumerate(g): r_[i+j]+=x*y
    return trim(r_)
def pdeg(f): return len(f)-1
# ---- CF of u = sum abar_m z^{-m-1} over F3 via Laurent series (coeff list from leading exponent e downward) ----
Prec=3000
def ls_inv(e,c):
    # c[0]!=0 ; series z^e (c0 + c1 z^-1 + ...) ; inverse z^-e (d0 + ...)
    n=len(c); d=[0]*n; inv0=pow(c[0],-1,p); d[0]=inv0
    for i in range(1,n):
        s=0
        for k in range(1,i+1): s+=c[k]*d[i-k]
        d[i]=(-s*inv0)%p
    return -e,d
u_c=[0]+[x%p for x in a[:Prec]]   # exponent 0 coefficient 0, then z^-1 -> a_0
# normalize
def norm(e,c):
    k=0
    while k<len(c) and c[k]%p==0: k+=1
    return e-k,c[k:]
e,c=norm(0,u_c)
e,c=ls_inv(e,c)
pq=[]
for j in range(400):
    # floor
    fl=[0]*(e+1) if e>=0 else []
    for k in range(len(c)):
        ex=e-k
        if ex<0: break
        fl[ex]=c[k]
    fl=trim(fl); pq.append(fl)
    # fractional part
    cc=c[:]; 
    for k in range(min(len(cc),e+1)): cc[k]=0
    e2,c2=norm(e,cc)
    if len(c2)<20: break
    e,c=ls_inv(e2,c2)
degs=[pdeg(x) for x in pq]
print('deg a_j:',degs[:40])
import pickle; pickle.dump(dict(pq=pq,a=a),open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'g1cf.pkl'),'wb'))
