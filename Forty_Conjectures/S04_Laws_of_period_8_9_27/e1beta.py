import os, sys, pickle; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from Lf import *
d=pickle.load(open(os.path.join(HERE,'e1g.pkl'),'rb'))
Dl=d['Dl']; Gb=[v%2 for v in d['Gam']]
R0n,R0d,R1n,R1d=pickle.load(open(os.path.join(HERE,'e1R.pkl'),'rb'))
R=Lel(F(R0n,R0d),F(R1n,R1d))
L=1100
Rs=lser(R,Gb,L)
a=[None,P(1,0),P(4,3),P(1,0),P(2,1)]
def aj(j): return a[(j-1)%4+1]
q={-1:0,0:1}; p={-1:1,0:0}
for j in range(1,130):
    q[j]=mul(aj(j),q[j-1])^q[j-2]; p[j]=mul(aj(j),p[j-1])^p[j-2]
ok=True; cnt=0
for j in range(1,120,4):
    s=deg(q[j])
    if 2*s+4>=L: break
    ql=[(q[j]>>l)&1 for l in range(s+1)]
    b1=sum(ql[l]*Dl[2*l+1] for l in range(s+1))%2
    b2=sum(ql[l]*Dl[2*l+2] for l in range(s+1))%2
    pair=sum(ql[l]*Rs[2*l+2] for l in range(s+1))%2
    # closed form via residues: Res(z q^2 R0~) + q(0)p(0)+q(1)p(1)
    ok&= (b1^b2)==pair==1; cnt+=1
print('beta1+beta2 == <z q^2, R> == 1 for',cnt,'d=4 gaps:',ok)
