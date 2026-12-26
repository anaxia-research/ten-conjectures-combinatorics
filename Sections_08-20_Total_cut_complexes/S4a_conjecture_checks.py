"""Checks of Conjectures 4.1 and 4.3-4.6 of Chauhan-Shukla-Vinayak (arXiv:2512.04486).
Dual complexes: D_k (no independent k-set) and E_3 (non-edges of G[s] form a matching). By Alexander duality
H_i(cut complex) = H^{N-i-3}(dual).  Betti numbers over GF(2) and GF(3)."""
from math import comb
def complex_from(N,ok):
    out=[[0]];lev=[0]
    while lev:
        nx=[f|1<<v for f in lev for v in range(f.bit_length(),N) if ok(f,v)]
        if nx: out.append(nx)
        lev=nx
    return out
def rank(rows,p):
    piv={};r=0
    for x in rows:
        while x:
            h=max(x)
            if h not in piv:
                i=pow(x[h],-1,p);piv[h]={a:b*i%p for a,b in x.items()};r+=1;break
            c=x[h]
            for a,b in piv[h].items():
                y=(x.get(a,0)-c*b)%p
                if y:x[a]=y
                else:x.pop(a,None)
    return r
def betti(F,p):
    rk=[0]*(len(F)+1)
    for d in range(1,len(F)):
        ix={f:i for i,f in enumerate(F[d-1])};rows=[]
        for f in F[d]:
            row={};g=f;s=1
            while g:
                b=g&-g;g^=b;row[ix[f^b]]=s%p;s=-s
            rows.append(row)
        rk[d]=rank(rows,p)
    return {d-1:len(F[d])-rk[d]-rk[d+1] for d in range(len(F)) if len(F[d])-rk[d]-rk[d+1]}
def prod(n,m,cyc):
    adj=[0]*(n*m)
    def e(a,b):adj[a]|=1<<b;adj[b]|=1<<a
    for i in range(n):
        for a in range(m):
            for b in range(a+1,m):e(i*m+a,i*m+b)
            if i+1<n:e(i*m+a,i*m+m+a)
            elif cyc:e(i*m+a,a)
    return adj
def ind(s,k,adj):
    if k==0:return True
    if bin(s).count('1')<k:return False
    b=s.bit_length()-1;r=s^(1<<b)
    return ind(r&~adj[b],k-1,adj) or ind(r,k,adj)
def D(k,adj):return complex_from(len(adj),lambda f,v:not ind(f&~adj[v],k-1,adj))
def E3(adj):
    def ok(f,v):
        g=f|1<<v;t=g
        while t:
            b=t.bit_length()-1;t^=1<<b
            if bin(g&~adj[b]&~(1<<b)).count('1')>1:return False
        return True
    return complex_from(len(adj),ok)
def dual(B,N):return {N-3-j:b for j,b in B.items()}
bad=0
def chk(name,F,N,pred,ps=(2,3)):
    global bad
    pred={i:b for i,b in pred.items() if b}
    for p in ps:
        B=dual(betti(F,p),N)
        if B!=pred:bad+=1;print("MISMATCH",name,p,B,pred)
    print("ok" if not bad else "??",name,pred,flush=True)
print("4.3 total 3-cut K_m x P_n")
for m,n in [(2,3),(2,4),(2,5),(3,3),(3,4),(3,5),(4,3),(4,4),(5,3)]:chk((m,n),D(3,prod(n,m,0)),m*n,{m*n-6:(n*n-3*n+2)*(m-1)**2//2})
print("4.5 total 3-cut K_m x C_n")
for m in range(3,8):chk((m,3),D(3,prod(3,m,1)),3*m,{3*m-6:(m*m-3*m+2)//2})
for m,n in [(2,4),(2,5),(3,4),(3,5),(4,4)]:chk((m,n),D(3,prod(n,m,1)),m*n,{m*n-6:(m-1)*((m-1)*n*n-(m-3)*n-2)//2})
for m,n in [(2,6),(2,7),(2,8),(3,6),(3,7)]:chk((m,n),D(3,prod(n,m,1)),m*n,{m*n-6:((m-1)**2*n*n-(m*m-4*m+3)*n+2)//2})
print("4.4 3-cut K_m x P_n")
for m in range(3,7):
    for n in range(3,8):chk((m,n),E3(prod(n,m,0)),m*n,{m*n-5:(m*m-3*m+2)*(n-1)//2,m*n-4:m*(m*n-m-2)*(n-2)//2})
print("4.6 3-cut K_m x C_n; n>=5 for every m by the extended formula")
for m in range(2,8):chk((m,4),E3(prod(4,m,1)),4*m,{4*m-5:2*m*m-5*m+3,4*m-4:2*m*(m-1)})
for m in range(2,6):
    for n in range(5,9):
        h=n*(n-3)//2*m*m-n*m+1
        assert m!=2 or h==2*n*n-8*n+1
        chk((m,n),E3(prod(n,m,1)),m*n,{m*n-5:n*comb(m-1,2),m*n-4:h})
print("4.1 total 2-cut of cycle powers, 2p+3<=n<=3p")
for p in range(3,9):
    for n in range(2*p+3,3*p+1):
        adj=[0]*n
        for i in range(n):
            for d in range(1,p+1):adj[i]|=1<<(i+d)%n|1<<(i-d)%n
        d=n-2*p;r=p//d
        pred={n-2*r-3:n-2*p-1} if p%d==0 else {n-2*r-4:1}
        if n<=17: chk((n,p),D(2,adj),n,pred,(2,))
print("ladder count of Agarwal et al. versus b_k(n,2,f), 1<=k<=n-1")
def bmu(n,r,v):return 2*sum(comb(n,j) for j in range(0,2*r-v+1) if j%2==v)-sum(comb(n,j) for j in range(r+1))
def ours(n,m,k,f):return sum(comb(n,i)*(m-1)**i for i in range(max(0,2*k-n),k))+((-1)**n*(f-1)*comb(n-1,2*k-n-1) if 2*k-n-1>=0 else 0)
c=[(n,t,k) for n in range(3,40) for t in(0,1) for k in range(1,n) if bmu(n,n-k,(n+t)%2)!=ours(n,2,k,2-2*t)]
print("ok" if not c else c[:5]);print("ALL OK" if not bad and not c else "FAILURES")
