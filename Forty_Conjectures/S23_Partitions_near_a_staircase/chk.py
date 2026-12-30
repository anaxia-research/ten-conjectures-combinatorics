import sys; sys.path.insert(0,'.')
from st import *
def labelled(q):
    Xq,E=H(q)
    labs=[label(q,U,V) for U,V in Xq]
    # normalize a -> offset relative to k
    return labs,E,Xq
def run(fam,h,kmax):
    res={}
    for k in range(1,kmax+1):
        q=k*k+h if fam=='sq' else k*(k+1)+h
        if fam=='sq' and not (0<=h<k): continue
        if fam=='p' and not (0<=h<=k): continue
        labs,E,Xq=labelled(q)
        base=k
        L=[(l[0]-base,)+l[1:] for l in labs]
        ES=frozenset(frozenset((L[x],L[y])) for x,y in map(tuple,E))
        res[k]=(frozenset(L),ES,len(E))
    return res
for fam in ['sq','p']:
    for h in range(0,6):
        r=run(fam,h,h+6)
        ks=sorted(r)
        print(fam,h,[(k,r[k][2]) for k in ks], 'stable from', [k for k in ks if all(r[k2][:2]==r[k][:2] for k2 in ks if k2>=k)][:1])
