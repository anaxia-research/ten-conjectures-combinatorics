# General H-fraction transducer. Letter = (U tuple, v, e): T = 1/(U - v x^e T'), U(0)=1.
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from poly import *
from trans import norm

def series_inv(a,n,p): return series_div((1,),a,n,p)

def try_emit2(M,b,p,kprev):
    a,bb,c,d=M
    al=add(a,bb,p); ga=add(c,d,p)
    if not ga: return None
    e0=val(ga)
    if val(c)+b<=e0: return None
    det=sub(mul(a,d,p),mul(bb,c,p),p)
    P=val(det)+b-2*e0   # M(Z) known mod x^P
    if val(al)<e0 or P<1: return None
    P=min(P,200)
    T=series_div(al[e0:],ga[e0:],P,p)
    if T[0]!=1: raise Exception('const %d'%T[0])
    iT=series_inv(tuple(T),P,p)
    deg=kprev+1
    U=[iT[i] if i<=deg and i<P else 0 for i in range(deg+1)]
    if deg>=P: return None
    R=[(U[i] if i<=deg else 0)-iT[i] for i in range(P)]
    R=[x%p for x in R]
    e=next((i for i in range(P) if R[i]),None)
    if e is None: return None
    v=R[e]; k=e-kprev-2
    return (trim(U),v,e),k

def emit2(M,let,p):
    U,v,e=let; a,bb,c,d=M
    return norm((sub(mul(U,a,p),c,p), sub(mul(U,bb,p),d,p), mul(xpow(e,v),a,p), mul(xpow(e,v),bb,p)),p)

def consume2(M,let,b,p):
    U,v,e=let; a,bb,c,d=M
    n10=xpow(e*b,(-v)%p); n11=subs_pow(U,b)
    return norm((mul(bb,n10,p), add(a,mul(bb,n11,p),p), mul(d,n10,p), add(c,mul(d,n11,p),p)),p)

def direct_letters(Y,p,K,kprev0=0):
    """true H-fraction letters of Y (Y[0]=1) from coefficients; returns list and ks"""
    Y=list(Y); L=[]; kprev=kprev0
    for j in range(K):
        n=len(Y)
        iT=series_inv(tuple(Y),n,p); deg=kprev+1
        U=[iT[i] for i in range(deg+1)]
        R=[((U[i] if i<=deg else 0)-iT[i])%p for i in range(n)]
        e=next((i for i in range(n) if R[i]),None)
        if e is None or e>n-5: break
        v=R[e]; L.append((trim(U),v,e)); k=e-kprev-2
        vi=pow(v,p-2,p); Y=[(x*vi)%p for x in R[e:]]
        kprev=k
    return L

def run(M0,b,p,Ltrue,nlet,maxsteps=10**7,kprev0=0):
    """process with bootstrap from Ltrue; returns letters, Ms (state before consuming i), ks"""
    M=norm(M0,p); L=[None]; kprev=kprev0; i=1; Ms={}; o_at={}
    steps=0
    while len(L)-1<nlet and steps<maxsteps:
        steps+=1
        r=try_emit2(M,b,p,kprev)
        if r is not None:
            let,k=r
            j=len(L)
            if j-1<len(Ltrue) and Ltrue[j-1]!=let: raise Exception('mismatch at %d: %s vs %s'%(j,let,Ltrue[j-1]))
            if let[1]==0: raise Exception('v=0')
            L.append(let); kprev=k; M=emit2(M,let,p)
        else:
            Ms[i]=M; o_at[i]=len(L)-1
            if i<len(L): let=L[i]
            elif i-1<len(Ltrue): let=Ltrue[i-1]
            else: raise Exception('stuck at i=%d'%i)
            M=consume2(M,let,b,p); i+=1
    return L,Ms,o_at
