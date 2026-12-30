import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f2x import *
# L = F2(x)(G), G^2 = ((1+x) G + (1+x^3))/x^3
ONE=F(1); X=F(P(1))
QA=F(P(1,0),P(3)); QB=F(P(3,0),P(3))   # G^2 = QA*G + QB
class Lel:
    def __init__(s,r0,r1=None):
        s.r0=r0 if isinstance(r0,F) else F(r0)
        s.r1=(r1 if isinstance(r1,F) else F(r1)) if r1 is not None else F(0)
    def __add__(s,o):
        o=o if isinstance(o,Lel) else Lel(o)
        return Lel(s.r0+o.r0,s.r1+o.r1)
    __radd__=__add__
    def __mul__(s,o):
        o=o if isinstance(o,Lel) else Lel(o)
        a,b,c,d=s.r0,s.r1,o.r0,o.r1
        # (a+bG)(c+dG)= ac + (ad+bc)G + bd G^2
        bd=b*d
        return Lel(a*c+bd*QB, a*d+b*c+bd*QA)
    __rmul__=__mul__
    def sq(s): return s*s
    def __repr__(s): return f"[{s.r0} + ({s.r1}) G]"
def ratparity(r):
    # r = A^2 + x B^2 with A,B rational: r = n/d = n d / d^2
    nd=mul(r.n,r.d)
    A=0;B=0
    for i in range(deg(nd)+1):
        if (nd>>i)&1:
            if i%2==0: A|=1<<(i//2)
            else: B|=1<<(i//2)
    return F(A,r.d),F(B,r.d)
ge=Lel(F(P(1,0)),F(P(2),P(1,0)))   # (1+x) + x^2/(1+x) G
go=Lel(F(1),F(P(1),P(1,0)))        # 1 + x/(1+x) G
def parity(S):
    a0,b0=ratparity(S.r0); a1,b1=ratparity(S.r1)
    Se=Lel(a0)+Lel(a1)*ge+Lel(X*b1)*go
    So=Lel(b0)+Lel(a1)*go+Lel(b1)*ge
    return Se,So
def ell(S):
    Se,So=parity(S)
    return Lel(X/F(P(1,0)))*(Se+Lel(X)*Se.sq()+Lel(X)*So)
def lser(S,Gb,L):
    # series of S given G series bits
    def ser(fr):
        v,c=fr.series(L+10)
        if v<0: raise ValueError('pole')
        return ([0]*v+c)[:L]
    a=ser(S.r0); b=ser(S.r1)
    r=a[:]
    for i in range(L):
        if b[i]:
            for j in range(L-i):
                if Gb[j]: r[i+j]^=1
    return r
