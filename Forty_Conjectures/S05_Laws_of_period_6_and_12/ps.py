# power series tools mod 2^K
def mahlerG(rho,L,mod):
    G=[0]*L; G[0]=1; k=1
    while k<L:
        new=[0]*L
        for i in range(L):
            if G[i]==0: continue
            for d,c in enumerate(rho):
                j=i+d*k
                if j>=L: break
                new[j]=(new[j]+G[i]*c)%mod
        G=new; k*=2
    return G
def mul(a,b,L,mod):
    r=[0]*L
    for i,x in enumerate(a[:L]):
        if x%mod==0: continue
        for j in range(min(len(b),L-i)):
            r[i+j]=(r[i+j]+x*b[j])%mod
    return r
def inv(a,L,mod):
    r=[0]*L; r[0]=pow(a[0],-1,mod)
    for n in range(1,L):
        s=0
        for k in range(1,min(n,len(a)-1)+1): s+=a[k]*r[n-k]
        r[n]=(-s*r[0])%mod
    return r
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
def hankvals(f,N,p,K):
    return [vpdet([[f[i+j] for j in range(n)] for i in range(n)],p,K) for n in range(1,N+1)]
# F2[z] polys as python ints (bit i = coeff z^i)
def pdeg(a): return a.bit_length()-1
def pmul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1; b>>=1
    return r
def cf_degrees(u,L):
    """u: list of bits u_1..u_{L} meaning u=sum u_m x^m (index m), m>=1. returns partial quotient degrees of uhat=sum u_m z^{-m}
    via Hankel rank pattern (s_j = indices where H_n(u/x) nonzero over F2)."""
    pass
