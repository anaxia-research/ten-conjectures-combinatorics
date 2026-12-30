import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from poly import *

def norm(M,p):
    g=()
    for e in M:
        if e: g=e if not g else gcd(g,e,p)
    M=tuple(divmod_(e,g,p)[0] if e else () for e in M)
    for e in M:
        if e:
            inv=pow(e[-1],p-2,p); break
    return tuple(scal(inv,e,p) for e in M)

def try_emit(M,B,p):
    a,b,c,d=M
    al=add(a,b,p); ga=add(c,d,p)
    if not ga: return None
    e=val(ga)
    if val(c)+B<=e: return None
    det=sub(mul(a,d,p),mul(b,c,p),p)
    if val(det)+B-2*e<3: return None
    if val(al)<e: return None
    s=series_div(al[e:],ga[e:],3,p)
    if s[0]!=1: raise Exception("const term %s"%s[0])
    u=(-s[1])%p; v=(s[2]-s[1]*s[1])%p
    return (u,v)

def emit(M,let,p):
    u,v=let; a,b,c,d=M
    U=trim([1,u])
    a2=sub(mul(U,a,p),c,p); b2=sub(mul(U,b,p),d,p)
    c2=mul(xpow(2,v),a,p); d2=mul(xpow(2,v),b,p)
    return norm((a2,b2,c2,d2),p)

def consume(M,let,B,p):
    u,v=let; a,b,c,d=M
    # N=[[0,1],[-v x^{2B}, 1+u x^B]]
    n10=xpow(2*B,(-v)%p); n11=trim([1]+[0]*(B-1)+[u]) if u else (1,)
    a2=mul(b,n10,p); b2=add(a,mul(b,n11,p),p)
    c2=mul(d,n10,p); d2=add(c,mul(d,n11,p),p)
    return norm((a2,b2,c2,d2),p)

def concrete(M0,B,p,nlet):
    M=norm(M0,p); L=[]; i=0; steps=[]
    while len(L)<nlet:
        let=try_emit(M,B,p)
        if let is not None:
            if let[1]==0: return L,'v=0 at %d'%len(L)
            L.append(let); M=emit(M,let,p); steps.append('E')
        else:
            if i>=len(L): return L,'stuck at i=%d'%i
            M=consume(M,L[i],B,p); i+=1; steps.append('C')
    return L,M

def direct(A,p,nlet):
    # A list coeffs, A[0]=1
    A=list(A); L=[]
    for k in range(nlet):
        if len(A)<3: break
        a1,a2=A[1],A[2]; u=(-a1)%p; v=(a2-a1*a1)%p
        if v==0: L.append((u,v)); break
        L.append((u,v))
        n=len(A)
        inv=series_div((1,),A,n,p)  # 1/A
        U=[1,u]+[0]*(n-2)
        num=[(U[j]-inv[j])%p for j in range(n)]
        assert num[0]==0 and num[1]==0
        vi=pow(v,p-2,p)
        A=[(x*vi)%p for x in num[2:]]
    return L
