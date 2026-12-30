import os, sys, pickle; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from Lf import *
R0n,R0d,R1n,R1d=pickle.load(open(os.path.join(HERE,'e1R.pkl'),'rb'))
R=Lel(F(R0n,R0d),F(R1n,R1d))
c=ell(R)
print('c0 =',c.r0, '\n   num',factor_str(c.r0.n),' den',factor_str(c.r0.d))
print('c1 =',c.r1, '\n   num',factor_str(c.r1.n),' den',factor_str(c.r1.d))
# numeric check: w=xZ, Z=Deltabar even part; w^2+w = c
d=pickle.load(open(os.path.join(HERE,'e1g.pkl'),'rb'))
Dl=d['Dl']; Gb=[v%2 for v in d['Gam']]
L=500
Z=[Dl[2*k] for k in range(L)]
w=[0]+Z[:L-1]
w2=[0]*L
for i in range(L):
    if 2*i<L and w[i]: w2[2*i]=1
lhs=[a^b for a,b in zip(w,w2)]
rhs=lser(c,Gb,L)
print('w^2+w=c numerically:',lhs[:L-5]==rhs[:L-5])
# check parity decomposition of Gamma
Se,So=parity(Lel(0,1))
pickle.dump((c.r0.n,c.r0.d,c.r1.n,c.r1.d),open(os.path.join(HERE,'e1c.pkl'),'wb'))
