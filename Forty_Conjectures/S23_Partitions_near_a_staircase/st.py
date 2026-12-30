import itertools, functools, sys
from math import isqrt
def parts(n, maxp=None):
    if maxp is None: maxp=n
    if n==0: yield (); return
    for p in range(min(n,maxp),0,-1):
        for r in parts(n-p,p): yield (p,)+r
@functools.lru_cache(None)
def P(n): return list(parts(n))
def d(U): return len(set(U))
def dist(a,b):
    L=max(len(a),len(b)); a=list(a)+[0]*(L-len(a)); b=list(b)+[0]*(L-len(b))
    return sum(abs(x-y) for x,y in zip(a,b))
def rho(q): return isqrt(4*q+1)-1
def X(q):
    r=rho(q); out=[]
    for i in range(q+1):
        for U in P(i):
            for V in P(q-i):
                if d(U)+d(V)==r: out.append((U,V))
    return out
def conj(l):
    if not l: return ()
    return tuple(sum(1 for x in l if x>=j) for j in range(1,l[0]+1))
def stair(s,U,V):
    # (delta_s sqcup V) + U'
    rows=sorted(list(range(s,0,-1))+list(V),reverse=True)
    Uc=conj(U)
    for i,x in enumerate(Uc): rows[i]+=x
    return tuple(rows)
def inv(s,lam):
    # lam has s distinct parts, size T_s+q: recover (U,V)
    vals=sorted(set(lam),reverse=True); r=len(vals); assert r==s
    L=vals+[0]; g=[L[i]-L[i+1] for i in range(r)]; m=[lam.count(v) for v in vals]
    U=[];V=[]
    for j in range(1,r+1):
        U+= [j]*(g[j-1]-1)
    for i in range(1,r+1):
        V+= [s+1-i]*(m[i-1]-1)
    return (tuple(sorted(U,reverse=True)),tuple(sorted(V,reverse=True)))
def label(q,U,V):
    # (j,P1..P4)
    r=rho(q); a=d(U); b=d(V)
    P1,P2=inv(a,U) if a>0 else ((),()); P3,P4=inv(b,V) if b>0 else ((),())
    return (a,P1,P2,P3,P4)
def H(q):
    Xq=X(q); E=set()
    for x,y in itertools.combinations(range(len(Xq)),2):
        (U,V),(W,Z)=Xq[x],Xq[y]
        if dist(U,W)+dist(V,Z)==2: E.add(frozenset((x,y)))
    return Xq,E
