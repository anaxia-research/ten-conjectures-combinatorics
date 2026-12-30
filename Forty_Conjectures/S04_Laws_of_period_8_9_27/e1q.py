import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f2x import *
a=[None,P(1,0),P(4,3),P(1,0),P(2,1)]  # a_1..a_4 periodic
def aj(j): return a[(j-1)%4+1]
q={-1:0,0:1}; p={-1:1,0:0}
for j in range(1,30):
    q[j]=mul(aj(j),q[j-1])^q[j-2]; p[j]=mul(aj(j),p[j-1])^p[j-2]
tau=P(8,4)
print('recurrence q_{j+8}=tau q_{j+4}+q_j holds:',all(q[j+8]==mul(tau,q[j+4])^q[j] for j in range(0,20)))
print('q_{j+4} = tau q_j + q_{j-4}?',[(j,q[j+4]==mul(tau,q[j])^q[j-4]) for j in range(0,6) if j-4>=-1])
def rev(poly,s):
    r=0
    for i in range(s+1):
        if (poly>>i)&1: r|=1<<(s-i)
    return r
for j in [1,5,9,3,7,11]:
    print(j,'s=',deg(q[j]),'q=',pstr(q[j]),' C=',pstr(rev(q[j],deg(q[j]))))
T=P(4,0)
for j0 in [1,3]:
    C0=rev(q[j0],deg(q[j0])); C1=rev(q[j0+4],deg(q[j0+4]))
    print('j0',j0,'C1+T*C0 =',pstr(C1^mul(T,C0)), '= x^?',factor_str(C1^mul(T,C0)))
