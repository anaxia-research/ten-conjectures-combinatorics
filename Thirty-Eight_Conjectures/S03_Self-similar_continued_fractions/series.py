import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from poly import *
def mahler_G(rho,B,p,N):
    G=[1]+[0]*(N-1); k=1
    while k<N:
        r=subs_pow(rho,k); new=[0]*N
        for i,x in enumerate(G):
            if x:
                for j,y in enumerate(r):
                    if i+j<N: new[i+j]=(new[i+j]+x*y)%p
        G=new; k*=B
    return G
