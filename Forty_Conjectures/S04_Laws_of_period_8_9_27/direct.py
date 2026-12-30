import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hl import series_Gb, vpdet
rho=[1,-1,0,0,1,3,2]; p=3; K=6; N=115
G=series_Gb(rho,2*N+4,p**K,3); f=[0]+G
bad=[]
for n in range(2,N+1):
    v=vpdet([[f[i+j] for j in range(n)] for i in range(n)],p,K)
    law=2 if n%27==1 else (1 if n%27 in (10,19) else 0)
    if v!=law: bad.append((n,v,law))
print('direct check n=2..%d against the law: mismatches'%N,bad)
# a second class member: add 27*(x^7 - 2x^9) and 27*x^3
rho2=[1,-1,0,27,1,3,2,27,0,-54]
G=series_Gb(rho2,2*N+4,p**K,3); f=[0]+G
bad=[]
for n in range(2,70):
    v=vpdet([[f[i+j] for j in range(n)] for i in range(n)],p,K)
    law=2 if n%27==1 else (1 if n%27 in (10,19) else 0)
    if v!=law: bad.append((n,v,law))
print('second class member n=2..69 mismatches',bad)
