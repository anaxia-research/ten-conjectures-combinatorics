import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ps import *
L=140; K=40; mod=2**K
rho=[1,-1,4,0,-2,-2]
G=mahlerG(rho,L,mod)
Ginv=inv(G,L,mod)
U=Ginv[:3]
print('U',[c if c<mod//2 else c-mod for c in U])
Psi=[0]*(L-3)
for i in range(3,L):
    assert Ginv[i]%2==0
    Psi[i-3]=((-Ginv[i])//2)%mod   # 1/G = U - 2x^3 Psi
v=hankvals(Psi,40,2,K-2)
print('nu2 H_m(Psi):',v)
print('expected E(m+2):',[[0,1,0,0,1,2,1,0][(m+2)%8] for m in range(1,41)])
