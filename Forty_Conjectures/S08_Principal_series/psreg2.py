import sys, itertools, random, numpy as np
n=int(sys.argv[1]); p=int(sys.argv[2]); l=int(sys.argv[3]); trials=int(sys.argv[4]) if len(sys.argv)>4 else 3
N=p**l
def inv_mod(a): return pow(int(a)%N,-1,N)
def isunit(a): return int(a)%p!=0
def canon(g):
    g=g%N; W=[]; piv=[]
    for j in range(n):
        v=g[:,j].copy()
        for t in range(j):
            v=(v - v[piv[t]]*W[t])%N
        cand=[i for i in range(n) if i not in piv and isunit(v[i])]
        i0=max(cand); v=(v*inv_mod(v[i0]))%N
        W.append(v); piv.append(i0)
    return np.array(W).T%N
def key(g): return tuple(g.flatten().tolist())
def matinv(g):
    # inverse mod N via sympy-free adjugate Gaussian elimination
    a=np.concatenate([g%N,np.eye(n,dtype=np.int64)],axis=1).astype(object)
    for c in range(n):
        r=next(r for r in range(c,n) if isunit(a[r,c]))
        a[[c,r]]=a[[r,c]]
        a[c]=(a[c]*inv_mod(a[c,c]))%N
        for r in range(n):
            if r!=c and a[r,c]%N: a[r]=(a[r]-a[r,c]*a[c])%N
    return np.array(a[:,n:],dtype=np.int64)%N
# unit group generators and characters of (Z/N)^x
units=[u for u in range(N) if u%p]
def unit_gens():
    if p>2:
        for g in units:
            if len({pow(g,k,N) for k in range(len(units))})==len(units): return [g]
    else:
        if l==1: return []
        if l==2: return [N-1]
        return [N-1,5]
UG=unit_gens()
def char_table(exps):
    # character sending UG[t] -> exp(2 pi i exps[t]/ord_t)
    tab={}
    ords=[]
    for g in UG:
        o=1; x=g
        while x!=1: x=x*g%N; o+=1
        ords.append(o)
    for ks in itertools.product(*[range(o) for o in ords]):
        x=1
        for g,k in zip(UG,ks): x=x*pow(g,k,N)%N
        tab[x]=np.exp(2j*np.pi*sum(e*k/o for e,k,o in zip(exps,ks,ords)))
    assert len(tab)==len(units)
    return tab,ords
# cosets by BFS
I=np.eye(n,dtype=np.int64)
gens=[]
for i in range(n):
    for j in range(n):
        if i!=j:
            E=I.copy(); E[i,j]=1; gens.append(E)
for i in range(n):
    for u in UG:
        D=I.copy(); D[i,i]=u; gens.append(D)
reps=[canon(I)]; idx={key(reps[0]):0}; q=[0]
while q:
    c=q.pop()
    for h in gens:
        g=canon(h@reps[c]%N)
        k=key(g)
        if k not in idx: idx[k]=len(reps); reps.append(g); q.append(len(reps)-1)
M=len(reps); print('n,p,l',n,p,l,'cosets',M,flush=True)
repinv=[matinv(g) for g in reps]
def action(h):
    # returns permutation perm[i]=j and b-matrices: h g_i = g_j b
    perm=[];bs=[]
    for i,g in enumerate(reps):
        hg=h@g%N; c=canon(hg); j=idx[key(c)]
        b=repinv[j]@hg%N
        assert all(b[r,s]==0 for r in range(n) for s in range(r)), b
        perm.append(j); bs.append(b)
    return perm,bs
def rho(h,chi):
    perm,bs=action(h); R=np.zeros((M,M),dtype=complex)
    for i,(j,b) in enumerate(zip(perm,bs)):
        R[j,i]=chi(b)
    return R
# regular matrices over F_p
def regular(A):
    vecs=[np.linalg.matrix_power(A,k)%p for k in range(n)]
    Mx=np.array([v.flatten() for v in vecs])%p
    # rank over F_p
    Mx=Mx.copy().astype(int); r=0
    rows,cols=Mx.shape
    for c in range(cols):
        pr=next((i for i in range(r,rows) if Mx[i,c]%p),None)
        if pr is None: continue
        Mx[[r,pr]]=Mx[[pr,r]]; Mx[r]=Mx[r]*pow(int(Mx[r,c]),-1,p)%p
        for i in range(rows):
            if i!=r and Mx[i,c]: Mx[i]=(Mx[i]-Mx[i,c]*Mx[r])%p
        r+=1
    return r==n
allA=[np.array(t,dtype=np.int64).reshape(n,n) for t in itertools.product(range(p),repeat=n*n)]
regA=[A for A in allA if regular(A)]
Ys=allA
zeta=np.exp(2j*np.pi/p)
# P = sum_k c(k) rho(k), k = I + p^{l-1} Y
for trial in range(trials):
    random.seed(trial*7+1)
    tabs=[]
    for i in range(n):
        tab,ords=char_table([random.randrange(o) for o in [None]*0] or [random.randrange(o) for o in char_table([0]*len(UG))[1]])
        tabs.append(tab)
    def chi(b): 
        v=1
        for i in range(n): v*=tabs[i][int(b[i,i])%N]
        return v
    P=np.zeros((M,M),dtype=complex)
    for Y in Ys:
        k=(I+p**(l-1)*Y)%N
        c=sum(zeta**(-(int(np.trace(A@Y))%p)) for A in regA)/len(Ys)
        if abs(c)>1e-12: P+=c*rho(k,chi)
    # B-chi isotypic subspace
    Bg=[]
    for i in range(n):
        for j in range(i+1,n):
            E=I.copy(); E[i,j]=1; Bg.append(E)
    for i in range(n):
        for u in UG:
            D=I.copy(); D[i,i]=u; Bg.append(D)
    S=np.concatenate([rho(b,chi)-chi(b)*np.eye(M) for b in Bg],axis=0)
    u,sv,vh=np.linalg.svd(S)
    V=vh[np.sum(sv>1e-8):].conj().T   # basis of V_chi
    endI=V.shape[1]
    tr=np.trace(V.conj().T@P@V).real
    abar=[tabs[i][(1+p**(l-1))%N] for i in range(n)]; dist=all(abs(abar[i]-abar[j])>1e-9 for i in range(n) for j in range(i+1,n))
    print(" trial",trial,"End(I)=",endI," End(reg)=",round(tr,6)," abar distinct:",dist,flush=True)
