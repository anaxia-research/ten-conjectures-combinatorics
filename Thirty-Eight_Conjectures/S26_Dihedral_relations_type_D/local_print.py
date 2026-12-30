import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gard import *
def show(n,w):
    m=n+1; out={}
    for gj in range(1,m+1):
        v=w[gj-1]; pc=n+2-gj; pv=(n+2-abs(v))*(1 if v>0 else -1); out[pc]=pv
    return '['+', '.join(('-' if out[c]<0 else '')+'e%d'%abs(out[c]) for c in sorted(out))+']'
for n,lam in [(6,7),(4,5)]:
    m=n+1
    tm=lambda i: (n+1-i) if i<=n-1 else (1 if i==n else 0)
    G=lambda i: gen(m,tm(i))
    Dl=lambda J: longest(m,sorted(tm(i) for i in J))
    def W(ws):
        w=tuple(range(1,m+1))
        for x in ws: w=comp(w,x)
        return w
    R=comp(inv(comp(G(n-3),G(lam))),Dl({n-3,n-2,n-1,lam}))
    t=W([G(n),G(n+1)]); h=W([G(n-1),G(lam)]); cp=W([G(n-2),G(n-3),G(n-1),G(n-2)]); Pt=Dl({n-1,n,n+1})
    print('D_%d:'%m,'R',show(n,R),'len',length(R),'| t',show(n,t),'| h',show(n,h),'| Psi(c_last)',show(n,cp),'| Psi(t)',show(n,Pt))
    if n==6:
        c=W([G(2),G(1),G(3),G(2)]); print('   c_{m-2}',show(n,c))
        print('   LHS',show(n,W([R,c,t,h])),length(W([R,c,t,h])),' RHS',show(n,W([h,cp,c,Pt])),length(W([h,cp,c,Pt])))
    else:
        print('   LHS',show(n,W([R,t,h])),length(W([R,t,h])),' RHS',show(n,W([h,cp,Pt])),length(W([h,cp,Pt])))
