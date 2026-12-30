import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ps import *
from cf2 import *
L=1200; K=4; mod=2**K
rho=[1,-1,4,0,-2,-2]
G=mahlerG(rho,L+3,mod); Gi=inv(G,L+3,mod)
Psi=[((-Gi[i])//2)%mod for i in range(3,L+3)]   # Psi mod 8 (K=4 -> Gi mod 16 -> Psi mod 8)
Pb=[c%2 for c in Psi]
u=[0]+Pb   # u = x*Psibar: u_m = Psibar_{m-1}
pq=cf(u,L,60)
print('deg a_j:',[pdeg(a) for a in pq])
print('a_j:',[bin(a) for a in pq[:12]])
# exact: zeta_1 = 1/uhat satisfies (z^3+1) zeta^2 + (z^4+z^3) zeta + z^2 = 0
A=(1<<3)|1; B=(1<<4)|(1<<3); C=(1<<2)
tr=quad_track(A,B,C,pq[:20])
for j,(a,b,c) in enumerate(tr[:14]): print(j,bin(a),bin(c))
