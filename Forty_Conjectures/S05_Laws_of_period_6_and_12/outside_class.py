# First failure (n, valuation, law) of each law up to n = 40, or None. The class modulo 16 is sufficient, not necessary:
# 1+8x+2x^2+7x^4 also follows the law, while 1+2x^2-x^4 (in the class modulo 8 only) fails at n = 10.
import os
import sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ps import mahlerG, hankvals
K=60
def first_fail(rho,shift,law,N=40):
    G=mahlerG(rho,2*N+10,2**K); f=G[shift:]
    v=hankvals(f,N,2,K)
    for n in range(1,N+1):
        if v[n-1]!=law(n): return n,v[n-1],law(n)
    return None
EA=[3,3,3,2,0,0,1,1,0,0,2,3]; EC=[2,2,0,1,0,2]
for rho in ([1,8,2,0,-1],[1,0,2,0,-1],[1,8,2,0,7]):
    print('A3',rho,first_fail(rho,0,lambda n:n-4+EA[n%12]))
for rho in ([1,-2,-1],[1,6,-1],[1,-2,7]):
    print('C2',rho,first_fail(rho,1,lambda n:n-2+EC[n%6]))
