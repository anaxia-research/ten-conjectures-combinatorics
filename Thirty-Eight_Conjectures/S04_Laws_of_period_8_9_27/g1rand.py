import os
import random,sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hl import *
random.seed(int(sys.argv[1]))
rho0=[1,0,-2,2,0,2]
rho=[c+9*random.randint(-2,2) for c in rho0]+[9*random.randint(-2,2) for _ in range(3)]
N=24
v=vals(rho,3,3,'G',N,3*N)
law=[(1 if n%9 in (4,6) else 2 if n%9==5 else 0) for n in range(1,N+1)]
print(rho,v==law,v)
