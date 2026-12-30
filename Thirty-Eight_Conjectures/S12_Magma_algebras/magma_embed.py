# Check: every n-dim algebra (random complex structure constants) is a subalgebra of C[S]
# for the universal magma S = {0} u {p_i} u {q_{i,r}}, r = (i',j',k) in [n]^3.
import itertools, random, numpy as np
def check(n, seed):
    rng=np.random.default_rng(seed)
    c=rng.normal(size=(n,n,n))+1j*rng.normal(size=(n,n,n))   # a_i a_j = sum_k c[i,j,k] a_k
    c[rng.random((n,n,n))<0.3]=0
    R=list(itertools.product(range(n),repeat=3))
    S=['z']+[('p',i) for i in range(n)]+[('q',i,r) for i in range(n) for r in R]
    idx={s:t for t,s in enumerate(S)}
    def mu(s,t):
        if s=='z' or t=='z': return 'z'
        if s[0]=='p' and t[0]=='q':
            i=s[1]; j=t[1]; (a,b,k)=t[2]
            if (a,b)==(i,j): return ('p',k)
            return 'z'
        if s[0]=='q' and t[0]=='q':
            i=s[1]; (a,b,k)=s[2]; j=t[1]; r=t[2]
            if (a,b)==(i,j): return ('q',k,r)
            return 'z'
        return 'z'
    xi={r:c[r] for r in R}
    X=np.zeros((n,len(S)),dtype=complex)
    for i in range(n):
        X[i,idx[('p',i)]]=1
        for r in R: X[i,idx[('q',i,r)]]=xi[r]
    # magma algebra product
    def prod(u,v):
        w=np.zeros(len(S),dtype=complex)
        for s in np.nonzero(u)[0]:
            for t in np.nonzero(v)[0]:
                w[idx[mu(S[s],S[t])]]+=u[s]*v[t]
        return w
    # embed C_0 into C[S]: g_s = f_s - f_z
    def emb(u):
        v=u.copy(); v[0]-=u[1:].sum(); return v
    err=0
    for i in range(n):
        for j in range(n):
            lhs=prod(emb(X[i]),emb(X[j]))
            rhs=emb(sum(c[i,j,k]*X[k] for k in range(n)))
            err=max(err,np.abs(lhs-rhs).max())
    return len(S),err
for n in (1,2,3):
    for seed in range(3): print(n,seed,check(n,seed))
