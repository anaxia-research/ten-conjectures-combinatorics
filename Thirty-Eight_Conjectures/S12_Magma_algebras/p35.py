import itertools, random
from fractions import Fraction as Fr
for n in (1,2,3):
    R=list(itertools.product(range(n),repeat=3))
    S=['0']+[('p',i) for i in range(n)]+[('q',i,r) for i in range(n) for r in R]
    def mul(s,t):
        if s=='0' or t=='0': return '0'
        if s[0]=='p' and t[0]=='q':
            i=s[1]; j,r=t[1],t[2]
            if r[0]==i and r[1]==j: return ('p',r[2])
            return '0'
        if s[0]=='q' and t[0]=='q':
            i,s3=s[1],s[2]; j,r=t[1],t[2]
            if s3[0]==i and s3[1]==j: return ('q',s3[2],r)
            return '0'
        return '0'
    c={(i,j,k):Fr(random.randint(-5,5)) for (i,j,k) in R}
    # element of F[S]: dict s->coef ; x_i = g(p_i)+sum xi_r g(q_{i,r}), g(s)=f_s-f_0
    def g(s): return {s:Fr(1),'0':Fr(-1)}
    def add(a,b,cf=1):
        for k,v in b.items(): a[k]=a.get(k,0)+cf*v
        return a
    X=[]
    for i in range(n):
        v=add({},g(('p',i)))
        for r in R: add(v,g(('q',i,r)),c[r])
        X.append(v)
    def prod(a,b):
        out={}
        for s,u in a.items():
            for t,w in b.items():
                st=mul(s,t); out[st]=out.get(st,0)+u*w
        return out
    for i in range(n):
        for j in range(n):
            lhs=prod(X[i],X[j]); rhs={}
            for k in range(n): add(rhs,X[k],c[(i,j,k)])
            keys=set(lhs)|set(rhs)
            assert all(lhs.get(k,0)==rhs.get(k,0) for k in keys)
    print(n,len(S),'ok')
