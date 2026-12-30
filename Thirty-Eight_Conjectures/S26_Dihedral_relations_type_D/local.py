import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gard import *
def check(n,lhs_desc,rhs_desc):
    pass
# D_7 local identity, paper labels: path 1..5, leaves 6 (plain), 7 (twisted) at 5
n=6; m=7
tm=lambda i: (n+1-i) if i<=n-1 else (1 if i==n else 0)
G=lambda i: gen(m,tm(i))
Dl=lambda J: longest(m,sorted(tm(i) for i in J))
def W(ws):
    w=tuple(range(1,m+1))
    for x in ws: w=comp(w,x)
    return w
def wordlen(ws): return sum(length(x) for x in ws)
R=comp(inv(comp(G(3),G(7))),Dl({3,4,5,7}))
c=W([G(2),G(1),G(3),G(2)]); t=W([G(6),G(7)]); h=W([G(5),G(7)])
cp=W([G(4),G(3),G(5),G(4)]); Pt=Dl({5,6,7})
L=[R,c,t,h]; Rr=[h,cp,c,Pt]
wl=W(L); wr=W(Rr)
print('lengths of factors L',[length(x) for x in L],'sum',wordlen(L),'W-length',length(wl))
print('lengths of factors R',[length(x) for x in Rr],'sum',wordlen(Rr),'W-length',length(wr))
print('equal in W',wl==wr)
print('normal forms equal',normalize(m,L)==normalize(m,Rr))
# D_5 base identity (n=4): path 1..3, leaves 4 (plain), 5 (twisted): R t h = h Psi(c1) Psi(t)
n=4; m=5
tm=lambda i: (n+1-i) if i<=n-1 else (1 if i==n else 0)
G=lambda i: gen(m,tm(i))
Dl=lambda J: longest(m,sorted(tm(i) for i in J))
def W(ws):
    w=tuple(range(1,m+1))
    for x in ws: w=comp(w,x)
    return w
R=comp(inv(comp(G(1),G(5))),Dl({1,2,3,5})); t=W([G(4),G(5)]); h=W([G(3),G(5)])
c1=W([G(2),G(1),G(3),G(2)]); Pt=Dl({3,4,5})
L=[R,t,h]; Rr=[h,c1,Pt]
print('D5: sums',sum(length(x) for x in L),sum(length(x) for x in Rr),'W-lengths',length(W(L)),length(W(Rr)),'eqW',W(L)==W(Rr),'nf eq',normalize(m,L)==normalize(m,Rr))
