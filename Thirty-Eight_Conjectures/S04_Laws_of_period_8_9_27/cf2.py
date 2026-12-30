# continued fraction over F2 of uhat = sum_{m>=1} u_m z^{-m}, with exact quadratic tracking
# Laurent series in z^{-1}: represent as (val, bits) where series = sum_{k} bits[k] z^{val-k}, i.e. leading exponent val
import sys
sys.setrecursionlimit(10000)
from ps import pmul, pdeg
def pmod2_add(a,b): return a^b
def pdivmod(a,b):
    q=0; db=pdeg(b)
    while a and pdeg(a)>=db:
        s=pdeg(a)-db; q^=1<<s; a^=b<<s
    return q,a
class LS:
    # truncated Laurent series in z^{-1}: coefficients c[k] of z^{e-k}, k=0..P-1
    def __init__(s,e,c): s.e=e; s.c=c
def ls_from_u(u,P):
    # u list u[1..]: coefficient of z^{-m}
    return LS(0,[0]+[u[m] for m in range(1,P)])  # z^0 coefficient 0
def normalize(a):
    k=0
    while k<len(a.c) and a.c[k]==0: k+=1
    if k==len(a.c): return None
    return LS(a.e-k,a.c[k:])
def inv_ls(a):
    a=normalize(a); n=len(a.c)
    # 1/(z^e * (1 + c1 z^-1 + ...)) = z^-e * series
    r=[0]*n; r[0]=1
    for i in range(1,n):
        s=0
        for k in range(1,i+1):
            if a.c[k] and r[i-k]: s^=1
        r[i]=s
    return LS(-a.e,r)
def floor_ls(a):
    # polynomial part: terms with exponent >=0
    poly=0
    for k in range(len(a.c)):
        ex=a.e-k
        if ex<0: break
        if a.c[k]: poly|=1<<ex
    return poly
def sub_poly(a,poly):
    c=a.c[:]
    for k in range(len(c)):
        ex=a.e-k
        if ex<0: break
        if (poly>>ex)&1: c[k]^=1
    return LS(a.e,c)
def cf(u,P,J):
    zeta=inv_ls(ls_from_u(u,P))
    out=[]
    for j in range(J):
        a=floor_ls(zeta); out.append(a)
        r=sub_poly(zeta,a)
        r=normalize(r)
        if r is None or len(r.c)<10: break
        zeta=inv_ls(r)
    return out
def quad_track(A,B,C,pqs):
    # zeta satisfies A z^2 + B z + C = 0; zeta = a + 1/zeta'
    res=[(A,B,C)]
    for a in pqs:
        A,B,C = pmul(A,pmul(a,a))^pmul(B,a)^C, B, A
        res.append((A,B,C))
    return res
