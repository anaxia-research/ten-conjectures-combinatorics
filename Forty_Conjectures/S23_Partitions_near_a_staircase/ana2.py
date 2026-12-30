import sys, itertools; sys.path.insert(0,'.')
from st import P, dist, stair
from chk2 import verts
def ldist(x,y): return sum(dist(a,b) for a,b in zip(x[1:],y[1:]))
fam=sys.argv[1]; h=int(sys.argv[2]); k=int(sys.argv[3])
vs=verts(fam,k,h)
from collections import Counter
C=Counter()
for x,y in itertools.combinations(vs,2):
    if x[0][0]!=y[0][0]: continue
    D=dist(x[1],y[1])+dist(x[2],y[2]); L=ldist(x[0],y[0])
    if L!=D:
        C[(x[0][0],D)]+=1
        if D==2 and C[(x[0][0],D)]<=3: print(x[0],y[0],'U',x[1],'W',y[1],'V',x[2],'Z',y[2])
print(sorted(C.items()))
