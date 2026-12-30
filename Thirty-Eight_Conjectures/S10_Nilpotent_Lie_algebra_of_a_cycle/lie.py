import itertools
from collections import defaultdict
P=1000003
def rank(rows):
    piv={};r=0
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
                inv=pow(row[c],P-2,P); piv[c]={k:v*inv%P for k,v in row.items()}; r+=1;break
    return r
def homology(nv,edges,mu):
    """graph on vertices 0..nv-1, edges list of (u,v) u<v; weight mu tuple. returns dict degree->dim"""
    m=len(edges)
    basis=[]
    for E in range(1<<m):
        cnt=[0]*nv
        for k,(u,v) in enumerate(edges):
            if E>>k&1: cnt[u]+=1;cnt[v]+=1
        xs=[mu[i]-cnt[i] for i in range(nv)]
        if all(x in(0,1) for x in xs):
            S=sum(1<<i for i in range(nv) if xs[i]==1)
            basis.append((S,E))
    lev=defaultdict(list)
    for S,E in basis: lev[bin(S).count('1')+bin(E).count('1')].append((S,E))
    eidx={e:k for k,e in enumerate(edges)}
    rk={}
    for d,L in lev.items():
        rows=[]
        for S,E in L:
            row={}
            word=[i for i in range(nv) if S>>i&1]+[nv+k for k in range(m) if E>>k&1]
            for a in range(len(word)):
                for b in range(a+1,len(word)):
                    u,v=word[a],word[b]
                    if v<nv and (u,v) in eidx:
                        e=eidx[(u,v)]
                        if E>>e&1: continue
                        rest=[w for w in word if w not in(u,v)]
                        pos=sum(1 for w in rest if w<nv+e)
                        s=(-1)**(a+b+1+pos)
                        key=(S&~(1<<u)&~(1<<v),E|1<<e)
                        row[key]=(row.get(key,0)+s)%P
                row={k:v for k,v in row.items() if v}
            if row: rows.append(row)
        rk[d]=rank(rows)
    H={d:len(L)-rk[d]-rk.get(d+1,0) for d,L in lev.items()}
    return {d:h for d,h in H.items() if h}
