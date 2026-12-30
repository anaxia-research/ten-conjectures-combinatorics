import os
import sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ps import mahlerG, hankvals
K=160; N=100
EA=[3,3,3,2,0,0,1,1,0,0,2,3]; EC=[2,2,0,1,0,2]
for rho in ([1,8,2,0,-1],[1,-8,18,16,15,32,-16]):
    G=mahlerG(rho,2*N+10,2**K); v=hankvals(G,N,2,K)
    print('A3',rho,all(v[n-1]==n-4+EA[n%12] for n in range(1,N+1)))
for rho in ([1,-2,-1],[1,14,15,16,-32]):
    G=mahlerG(rho,2*N+10,2**K); v=hankvals(G[1:],N,2,K)
    print('C2',rho,all(v[n-1]==n-2+EC[n%6] for n in range(1,N+1)))
