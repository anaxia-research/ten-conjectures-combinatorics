# group arithmetic in Br(D_m) via Delta^{-r} * P (P positive, Garside normal form)
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gard import *
class Grp:
    def __init__(s,m):
        s.m=m; s.D=longest(m,range(m)); s.Dinv=inv(s.D); s.idn=tuple(range(1,m+1))
    def tau(s,w): return comp(comp(s.D,w),s.Dinv)  # Delta w Delta^{-1}
    def norm(s,r,P):
        P=normalize(s.m,P)
        # absorb leading Deltas
        while P and P[0]==s.D and r>0: P=P[1:]; r-=1
        return (r,tuple(P))
    def mul(s,x,y):
        # Delta^{-a}P * Delta^{-b}Q = Delta^{-a-b} tau^{b}(P) Q   since P Delta^{-b} = Delta^{-b} tau^b(P)
        a,P=x; b,Q=y
        Pt=list(P)
        for _ in range(b%2 if True else b): pass
        # tau has order <=2
        if b%2==1: Pt=[s.tau(f) for f in Pt]
        return s.norm(a+b,Pt+list(Q))
    def pos(s,fs): return s.norm(0,list(fs))
    def inv_el(s,x):
        # (Delta^{-a} P)^{-1} = P^{-1} Delta^{a}; P^{-1} for P=p1..pk: p_k^{-1}..p_1^{-1}, p^{-1} = (p^{-1}Delta) Delta^{-1} = d(p) Delta^{-1}
        a,P=x; res=(0,())
        for p in reversed(P):
            dp=comp(inv(p),s.D)   # p^{-1} Delta as perm (simple)
            tdp=s.tau(dp)
            res=s.mul(res,(1,(tdp,) if tdp!=s.idn else ()))
        # times Delta^{a}: Delta^a = (0,[D]*a)
        res=s.mul(res,(0,tuple([s.D]*a)))
        return res
    def eq(s,x,y):
        a,P=x; b,Q=y
        r=max(a,b)
        Pp=[s.D]*(r-a)+list(P); Qp=[s.D]*(r-b)+list(Q)
        return normalize(s.m,Pp)==normalize(s.m,Qp)
