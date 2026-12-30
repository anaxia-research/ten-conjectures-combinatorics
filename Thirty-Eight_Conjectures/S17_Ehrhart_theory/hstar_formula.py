import itertools, random, sys
from math import comb
exec(open('check.py').read().split("random.seed")[0])
def classes_quot(n,le):
    cls=[]; seen=set()
    for i in range(n):
        if i in seen: continue
        K=[j for j in range(n) if le[i][j] and le[j][i]]; seen|=set(K); cls.append(K)
    return cls
def chains(cls,le):
    k=len(cls); lt=[[le[cls[a][0]][cls[b][0]] and a!=b for b in range(k)] for a in range(k)]
    out=[]
    for mask in range(1,1<<k):
        S=[a for a in range(k) if mask>>a&1]
        if all(lt[a][b] or lt[b][a] for a in S for b in S if a!=b): out.append(S)
    return out
def hstar(n,le,D):
    cls=classes_quot(n,le); ch=chains(cls,le); k=len(cls)
    poly=[0]*(D+1)
    for u in itertools.product(range(D+1),repeat=k):
        c=max([sum(u[a] for a in S) for S in ch]+[0])
        if c>D: continue
        term=[0]*(D+1); term[c]=1
        for a in range(k):
            if u[a]>0:
                s=len(cls[a]); new=term[:]
                for d in range(D+1-s): new[d+s]-=term[d]
                term=new
        for d in range(D+1): poly[d]+=term[d]
    return poly
random.seed(int(sys.argv[1]))
for trial in range(int(sys.argv[2])):
    n=random.choice([5,6]); le=random_preorder(n,float(sys.argv[3]))
    D=n+2; h=hstar(n,le,D)
    L=[sum(h[j]*comb(m-j+n,n) for j in range(0,min(m,n)+1)) for m in (1,2)]
    a=[count(n,le,m) for m in (1,2)]
    print(n,h,L,a,'OK' if (L==a and all(x==0 for x in h[n+1:]) and h[:n+1]==h[:n+1][::-1]) else 'BAD',flush=True)
