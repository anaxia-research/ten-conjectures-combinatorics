import os
import pickle,sys
res=pickle.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'split.pkl'),'rb'))
def deg(a): return a.bit_length()-1
def ls_inv(e,c):
    n=len(c); r=[0]*n; r[0]=1
    for i in range(1,n):
        s=0
        for k in range(1,i+1): s^=c[k]&r[i-k]
        r[i]=s
    return -e,r
def cf(T):
    k0=0
    while T[k0]==0: k0+=1
    e,c=ls_inv(-1-k0,T[k0:])
    qs=[]
    for j in range(60):
        a=0
        for k in range(e+1):
            if c[k]: a|=1<<(e-k)
        qs.append(a)
        rest=c[e+1:]; k=0
        while k<len(rest) and rest[k]==0: k+=1
        if len(rest)-k<12: break
        e,c=ls_inv(-1-k,rest[k:])
    return qs
for name in 'eo':
    qs=cf(res[name][0])
    print(name,[bin(a)[2:] for a in qs[:14]]); print(' degs',[deg(a) for a in qs])
