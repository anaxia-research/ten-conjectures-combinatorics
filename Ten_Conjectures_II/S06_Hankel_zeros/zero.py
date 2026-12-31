import sys
from fractions import Fraction as Fr
import sympy as sp
from cyc import Field
from rec import direct, gt_direct2, level
from functools import lru_cache
tt,xx=sp.symbols('t x')
d=int(sys.argv[1]); N=int(sys.argv[2])
F=Field(d); z=F.zeta(); T=F.sc(2,z)
# base polynomials for n=3,4 (k=1): evaluate at t=T, x=T^2/2^j
basepol={n:(sp.Poly(direct(n,tt,xx),tt,xx),sp.Poly(gt_direct2(n,tt,xx),tt,xx)) for n in (2,3,4)}
def ev(P,tv,xv):
    r=F.zero()
    for (a,b),c in P.terms():
        r=F.add(r,F.sc(Fr(int(c)),F.mul(F.pw(tv,a),F.pw(xv,b))))
    return r
def tpow(e): return F.pw(T,e)
sys.setrecursionlimit(100000)
memo={}
def hg(n,j):
    """(h,g) up to a common nonzero factor; weights (1,t,..,t^k, t^{k+1}/2^j)"""
    key=(n,j)
    if key in memo: return memo[key]
    k=level(n)
    xv=F.sc(Fr(1,2**j),tpow(k+1+j))
    if n<=4:
        r=(ev(basepol[n][0],T,xv),ev(basepol[n][1],T,xv)); memo[key]=r; return r
    D=F.add(xv,F.neg(F.sc(2,tpow(k))))
    t2k=tpow(2*k)
    if n<=3*2**(k-1):
        h1,g1=hg(2**(k+1)-n+1,0); e=2*n-2**(k+1)-1; s=(-1)**n
        if F.iszero(D):
            r=(F.mul(t2k,g1),F.zero()) if e==1 else (F.zero(),F.zero())
        else:
            r=(F.add(F.sc(-s,F.mul(D,h1)),F.mul(t2k,g1)), F.sc(s,F.mul(D,g1)))
    else:
        h1,g1=hg(n-2**k,j+1); s=(-1)**n
        if F.iszero(D): r=(F.zero(),F.zero())
        else: r=(F.add(F.mul(D,h1),F.sc(s,F.mul(t2k,g1))), F.mul(D,g1))
    # normalize by content to keep numbers small
    import math
    vals=[c for c in r[0]+r[1] if c!=0]
    if vals:
        num=0; den=0
        for c in vals: num=math.gcd(num,c.numerator); den=math.gcd(den,c.denominator)
        f=Fr(den,num)
        r=(F.sc(f,r[0]),F.sc(f,r[1]))
    memo[key]=r; return r
def inA(n):
    # A_d : union over l>=d+1, odd s of (2^l s - z -1, 2^l s + z + 1]
    l=d+1
    while 2**l - 2**l < n+2**(l+1):
        q,r=divmod(l,d)
        if r==0: q,r=q-1,d
        zz=2**r*(2**(q*d)-1)//(2**d-1)-(2 if r<d else 1)
        if 2**l > 4*n+8: break
        s=1
        while 2**l*s - zz - 1 < n:
            if 2**l*s-zz-1 < n <= 2**l*s+zz+1: return True
            s+=2
        l+=1
    return False
bad=[]; nz=[]
for n in range(5,N+1):
    h,g=hg(n,0)
    Z=F.iszero(h)
    if not Z: nz.append(n)
    if Z!=inA(n): bad.append(n)
print('d',d,'N',N,'mismatches',bad[:20],len(bad))
print('nonzero n:',nz[:60])
