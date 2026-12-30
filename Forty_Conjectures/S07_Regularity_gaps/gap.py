import sys, math
from math import gcd
def semig(gens, N):
    m = bytearray(N+1); m[0]=1
    g=[x for x in gens if x>0]
    for i in range(1,N+1):
        for a in g:
            if a<=i and m[i-a]: m[i]=1; break
    return m
def frob(m):
    for i in range(len(m)-1,-1,-1):
        if not m[i]: return i
    return -1
def analyze(S,d):
    S=sorted(set(S)); T=sorted(d-s for s in S)
    if gcd(*S)!=1: return None
    N=4*d*d+10
    sig=semig(S,N); th=semig(T,N)
    pS=frob(sig); pT=frob(th)
    if pS>=N-2*d or pT>=N-2*d: raise Exception("N small")
    # bitsets
    sigb=0; thb=0
    # build masks lazily
    def mask(arr,L):
        v=0
        for i in range(L+1):
            if arr[i]: v|=1<<i
        return v
    Lmax=N
    cur=1 # 0S
    sets=[cur]
    n=0
    rJ=None
    while True:
        nxt=0
        for s in S: nxt|=cur<<s
        if rJ is None and nxt==(cur|(cur<<d)): rJ=n
        sets.append(nxt); cur=nxt; n+=1
        if rJ is not None: break
        if n>4*d: return None
    # regF
    def Dn(n):
        v=0
        for u in range(n*d+1):
            if sig[u] and th[n*d-u]: v|=1<<u
        return v
    n=rJ
    while True:
        while len(sets)<=n:
            c=sets[-1]; nx=0
            for s in S: nx|=c<<s
            sets.append(nx)
        if sets[n]==Dn(n): regF=n; break
        n+=1
    # M
    M=0
    for n in range(1,(pS+pT+1)//d+1):
        nd=n*d; prev=None
        for u in range(nd+1):
            a=sig[u]; b=th[nd-u]
            if a or b:
                typ = 'D' if (a and b) else ('A' if a else 'B')
                if prev is not None and {prev,typ}=={'A','B'}:
                    M=n; break
                prev=typ
    regR=max(regF,M+1)
    return dict(pS=pS,pT=pT,rJ=rJ,regF=regF,M=M,regR=regR,gap=regR-regF)
if __name__=="__main__":
    print(analyze([0,70,180,257],257))
