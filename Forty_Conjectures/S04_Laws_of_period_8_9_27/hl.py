import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def series_Gb(rho,L,mod,b):
    G=[0]*L; G[0]=1; k=1
    while k<L:
        new=[0]*L
        for i in range(L):
            if G[i]==0: continue
            for d,c in enumerate(rho):
                j=i+d*k
                if j>=L: break
                new[j]=(new[j]+G[i]*c)%mod
        G=new; k*=b
    return G
def vpdet(M,p,K):
    mod=p**K; M=[r[:] for r in M]; n=len(M); val=0
    for c in range(n):
        best=None;bv=K+1
        for r in range(c,n):
            for cc in range(c,n):
                x=M[r][cc]%mod
                if x:
                    v=0
                    while x%p==0: x//=p; v+=1
                    if v<bv: bv=v;best=(r,cc)
            if bv==0: break
        if best is None: return None
        r,cc=best; M[c],M[r]=M[r],M[c]
        for row in M: row[c],row[cc]=row[cc],row[c]
        val+=bv; piv=M[c][c]//p**bv; pinv=pow(piv,-1,mod)
        for r in range(c+1,n):
            x=M[r][c]%mod
            if x==0: continue
            f=((x//p**bv)*pinv)%mod
            M[r]=[(a-f*b)%mod for a,b in zip(M[r],M[c])]
    return val
def vals(rho,b,p,shift,N,K):
    L=2*N+4; G=series_Gb(rho,L,p**K,b)
    if shift=='G': f=G
    elif shift=='S': f=G[1:]
    elif shift=='X': f=[0]+G
    return [vpdet([[f[i+j] for j in range(n)] for i in range(n)],p,K) for n in range(1,N+1)]
