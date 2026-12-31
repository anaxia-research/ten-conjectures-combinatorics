# Hankel determinants of weighted binary sum of digits, weights (1,t,...,t^k,x)
import sympy as sp
from functools import lru_cache
t,x=sp.symbols('t x')
def s_w(m,w):
    r=0;j=0
    while m:
        if m&1: r+=w[j]
        m>>=1;j+=1
    return r
def level(n):
    k=0
    while not (2**k < n <= 2**(k+1)): k+=1
    return k
def direct(n,tv,xv):
    if n==1: k=0
    else: k=level(n)
    w=[tv**i for i in range(k+1)]+[xv]+[0]*5
    M=sp.Matrix(n,n,lambda i,j: s_w(i+j,w))
    return sp.expand(M.det())
def gt_direct(n,tv,xv):
    # G~ : need definition; skip
    pass
if __name__=="__main__":
    for n in range(2,9):
        print(n, sp.factor(direct(n,t,x)))

def gt_direct2(n,tv,xv):
    k=0 if n==1 else level(n)
    w=[tv**i for i in range(k+1)]+[xv]+[0]*5
    d=lambda m: s_w(m+1,w)-s_w(m,w)
    M=sp.Matrix(n,n,lambda i,j: d(i+j) if j<n-1 else 1)
    return sp.expand(M.det())
def hg(n,tv,xv):
    """recursion; returns (h,g) as sympy exprs in tv,xv"""
    if n<=4:
        return direct(n,tv,xv), gt_direct2(n,tv,xv)
    k=level(n); D=xv-2*tv**k
    if n<=3*2**(k-1):
        h1,g1=hg(2**(k+1)-n+1,tv,tv**k); e=2*n-2**(k+1)-1
        h=(-1)**n*D**e*(-h1)+ D**(e-1)*tv**(2*k)*g1
        g=(-1)**n*D**e*g1
    else:
        h1,g1=hg(n-2**k,tv,xv/2); c=sp.Integer(2)**(2*n-3*2**k-1)
        h=c*(D**(2**k)*h1+(-1)**n*tv**(2*k)*D**(2**k-1)*g1)
        g=c*D**(2**k)*g1
    return sp.expand(h),sp.expand(g)
