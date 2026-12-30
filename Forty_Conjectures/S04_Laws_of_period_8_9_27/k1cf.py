import sys,pickle
p=3; MOD=27
rho=[1,-1,0,0,1,3,2]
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
LG=3000
a=mahler3(rho,LG,MOD)
f=[0]+a[:LG-1]          # f = xG
def trim(f):
    f=[c%p for c in f]
    while f and f[-1]==0: f.pop()
    return f
def ls_inv(e,c):
    n=len(c); d=[0]*n; inv0=pow(c[0],-1,p); d[0]=inv0
    for i in range(1,n):
        s=0
        for k in range(1,i+1): s+=c[k]*d[i-k]
        d[i]=(-s*inv0)%p
    return -e,d
def norm(e,c):
    k=0
    while k<len(c) and c[k]%p==0: k+=1
    return e-k,c[k:]
Prec=1500
u_c=[0]+[x%p for x in f[:Prec]]
e,c=norm(0,u_c); e,c=ls_inv(e,c)
pq=[]
for j in range(300):
    fl=[0]*(e+1) if e>=0 else []
    for k in range(len(c)):
        ex=e-k
        if ex<0: break
        fl[ex]=c[k]
    pq.append(trim(fl))
    cc=c[:]
    for k in range(min(len(cc),e+1)): cc[k]=0
    e2,c2=norm(e,cc)
    if len(c2)<30: break
    e,c=ls_inv(e2,c2)
print([len(x)-1 for x in pq[:60]])
s=0; S=[0]
for x in pq: s+=len(x)-1; S.append(s)
print('s_j:',S[:40])
pickle.dump(dict(pq=pq,a=a,f=f),open('k1cf.pkl','wb'))
