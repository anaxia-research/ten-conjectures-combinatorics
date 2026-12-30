import sys, itertools; sys.path.insert(0,'.')
from st import P, dist, stair
from chk2 import verts
def ldist(x,y): return sum(dist(a,b) for a,b in zip(x[1:],y[1:]))
fam=sys.argv[1]
for h in range(1,7):
  for k in ([h+1,h+2,h+3] if fam=='sq' else [h,h+1,h+2]):
    vs=verts(fam,k,h)
    cross=0; ovE=0; minD=99
    for x,y in itertools.combinations(vs,2):
        D=dist(x[1],y[1])+dist(x[2],y[2])
        if x[0][0]!=y[0][0]:
            if D==2: cross+=1
            continue
        L=ldist(x[0],y[0])
        if L!=D:
            minD=min(minD,D)
            if D==2: ovE+=1
    print(fam,'h',h,'k',k,'cross',cross,'overlap-edges',ovE,'min true D among overlapping pairs',minD,flush=True)
