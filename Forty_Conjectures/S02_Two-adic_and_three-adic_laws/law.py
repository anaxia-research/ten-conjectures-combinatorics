import random,sys
def series_G(rho,L,mod):
    G=[0]*L; G[0]=1
    k=1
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
def v2det(M,K):
    mod=1<<K
    M=[row[:] for row in M]; n=len(M); val=0
    for c in range(n):
        best=None;bv=K+1
        for r in range(c,n):
            for cc in range(c,n):
                x=M[r][cc]%mod
                if x:
                    v=(x&-x).bit_length()-1
                    if v<bv: bv=v;best=(r,cc)
            if bv==0: break
        if best is None: return None
        r,cc=best
        M[c],M[r]=M[r],M[c]
        for row in M: row[c],row[cc]=row[cc],row[c]
        val+=bv
        p=M[c][c]>>bv  # odd
        pinv=pow(p,-1,mod)
        for r in range(c+1,n):
            x=M[r][c]%mod
            if x==0: continue
            # x divisible by 2^bv since bv minimal
            f=((x>>bv)*pinv)%mod
            M[r]=[(a-f*b)%mod for a,b in zip(M[r],M[c])]
    return val
def check(rho,N,K):
    L=2*N+2
    G=series_G(rho,L,1<<K)
    f=[0]+G
    out=[]
    for n in range(2,N+1):
        M=[[f[i+j] for j in range(n)] for i in range(n)]
        v=v2det(M,K)
        exp=2*n-4+(1 if n%4==1 else 0)
        out.append((n,v,exp))
        if v!=exp: return False,(n,v,exp)
    return True,None
N=int(sys.argv[1]); K=2*N+20
print(check([1,3,9],N,K))
random.seed(int(sys.argv[2]))
for t in range(int(sys.argv[3])):
    d=random.randint(2,9)
    rho=[1,3+16*random.randint(-3,3),9+16*random.randint(-3,3)]+[16*random.randint(-3,3) for _ in range(d-2)]
    print(rho,check(rho,N,K))
