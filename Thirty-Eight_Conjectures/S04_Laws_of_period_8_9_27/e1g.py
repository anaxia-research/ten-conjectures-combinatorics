import os; HERE=os.path.dirname(os.path.abspath(__file__))
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ps import *
from cf2 import *
L=1200; K=6; mod=2**K
rho=[1,-1,4,0,-2,-2]
G=mahlerG(rho,L+3,mod); Gi=inv(G,L+3,mod)
Psi=[((-Gi[i])//2)%mod for i in range(3,L+3)]   # Psi mod 2^(K-1)
# Gamma = 1/(1+x + x^{e1}/(1+x + x^{e2}/(...))) e = 5,5,3,3 periodic ; compute by iterating from deep level
def gamma_series(L,mod,depth=None):
    es=[5,5,3,3]
    # number of levels needed: each level shifts by >=3, so depth ~ L/3
    depth=depth or L//3+5
    Y=[0]*L  # tail approx 0
    for j in range(depth,-1,-1):
        e=es[j%4]   # Y_j = 1/(1+x + x^{e_{j+1}} Y_{j+1}); e_{j+1}=es[j%4]
        den=[0]*L; den[0]=1; den[1]=(den[1]+1)%mod
        for i in range(L-e): den[i+e]=(den[i+e]+Y[i])%mod
        Y=inv(den,L,mod)
    return Y
Gam=gamma_series(L,mod)
print('Gamma mod 2 == Psi mod 2:',all((Gam[i]-Psi[i])%2==0 for i in range(L)))
Dl=[((Psi[i]-Gam[i])//2)%2 for i in range(L)]
print('Deltabar:',''.join(map(str,Dl[:80])))
import pickle; pickle.dump(dict(Psi=Psi,Gam=Gam,Dl=Dl),open(os.path.join(HERE,'e1g.pkl'),'wb'))
# convergent denominators q_j over F2 (z polys), and check gap quantities
u=[0]+[c%2 for c in Psi]
pq=cf(u,L,200)
q=[1,pq[0]]; qm=[0,1]
qs=[1]
qa,qb=0,1  # q_{-1}, q_0
for a in pq:
    qa,qb=qb,pmul(a,qb)^qa
    qs.append(qb)
# qs[j]=q_j, s_j=deg
res=[]
for j in range(0,150):
    qj=qs[j]; s=pdeg(qj); d=pdeg(pq[j])  if j<len(pq) else None  # a_{j+1}=pq[j]
    d=pdeg(pq[j])
    if d<2: continue
    coeffs=[(qj>>l)&1 for l in range(s+1)]
    def beta(i): return sum(coeffs[l]*Dl[2*l+i] for l in range(s+1))%2
    res.append((j,s,d,beta(0),beta(1),beta(2)))
print([(s,d,b0) for (j,s,d,b0,b1,b2) in res][:30])
print('d=4 gaps b1+b2:',[(b1+b2)%2 for (j,s,d,b0,b1,b2) in res if d==4][:40])
print('all D=1:',all(r[3]==1 for r in res),' all b1+b2=1 at d=4:',all((r[4]+r[5])%2==1 for r in res if r[2]==4), len(res))
