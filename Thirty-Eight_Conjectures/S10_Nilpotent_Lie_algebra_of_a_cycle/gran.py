import itertools
from collections import defaultdict
P=1000003
def rank(rows):
    piv={}
    r=0
    for row in rows:
        row=dict(row)
        while row:
            c=min(row)
            if c in piv:
                f=row[c]
                for k,v in piv[c].items():
                    nv=(row.get(k,0)-f*v)%P
                    if nv: row[k]=nv
                    else: row.pop(k,None)
            else:
                inv=pow(row[c],P-2,P)
                piv[c]={k:v*inv%P for k,v in row.items()}
                r+=1;break
    return r
def run(n):
    # generators x_0..x_{n-1}, e_i=[x_i,x_{i+1}] index n+i
    tot=0;ok=True;pred=0
    # group by weight
    W=defaultdict(list)
    for S in range(1<<n):
        for E in range(1<<n):
            mu=tuple((S>>i&1)+(E>>i&1)+(E>>((i-1)%n)&1) for i in range(n))
            W[mu].append((S,E))
    for mu,bas in W.items():
        lev=defaultdict(list)
        for S,E in bas: lev[bin(S).count('1')+bin(E).count('1')].append((S,E))
        rk={}
        for d,L in lev.items():
            rows=[]
            for S,E in L:
                row={}
                word=[i for i in range(n) if S>>i&1]+[n+i for i in range(n) if E>>i&1]
                for a in range(len(word)):
                    for b in range(a+1,len(word)):
                        u,v=word[a],word[b]
                        if v<n:
                            if (v-u)%n==1: e,sg=u,1
                            elif (u-v)%n==1: e,sg=v,-1
                            else: continue
                            if E>>e&1: continue
                            rest=[w for w in word if w not in(u,v)]
                            # sign (-1)^{a+b} e ^ rest
                            pos=sum(1 for w in rest if w<n+e)
                            s=sg*(-1)**(a+b+1+pos)
                            row[(S&~(1<<u)&~(1<<v),E|1<<e)]=s%P
                if row: rows.append(row)
            rk[d]=rank(rows)
        H={d:len(L)-rk[d]-rk.get(d+1,0) for d,L in lev.items()}
        nz=[d for d in H if H[d]]
        if len(nz)>1: ok=False
        dim=sum(H.values());tot+=dim
        if all(m in(1,2) for m in mu):
            a=mu.count(1);b=mu.count(2)
            exp=2 if (b-a)%3==0 else 1
            assert dim==exp,(mu,dim)
    L=[2,1]
    for i in range(n): L.append(L[-1]+L[-2])
    print(n,ok,tot,2**n*L[n]+(2**n-4*(-1)**n)//3)
for n in range(3,8): run(n)
