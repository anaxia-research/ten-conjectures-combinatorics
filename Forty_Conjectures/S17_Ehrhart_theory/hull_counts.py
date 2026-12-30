# Independent check: count lattice points of m*R^vee_tau via H-representation from scipy ConvexHull,
# compare tau vs tau^op, and against formula h*(t)=sum_u t^{c(u)} prod_{u_K>0}(1-t^{|K|}).
import itertools, random, numpy as np
from scipy.spatial import ConvexHull
from fractions import Fraction
def ideals(n,le):
    out=[]
    for mask in range(1,1<<n):
        S=[i for i in range(n) if mask>>i&1]
        ok=all((mask>>a)&1 for b in S for a in range(n) if le[a][b])
        if ok: out.append(S)
    return out
def verts(n,le):
    V=[]
    for i in range(n):
        v=[0]*n; v[i]=-1; V.append(v)
    for S in ideals(n,le):
        v=[0]*n
        for i in S: v[i]=1
        V.append(v)
    return np.array(V,dtype=float)
def count(n,le,m):
    V=verts(n,le); H=ConvexHull(V)
    eq=H.equations # a.x+b<=0
    cnt=0
    rng=range(-m,m+1)
    for z in itertools.product(rng,repeat=n):
        z=np.array(z,dtype=float)
        if np.all(eq[:,:-1]@z+eq[:,-1]*m<=1e-9): cnt+=1
    return cnt
def random_preorder(n,p=0.35):
    # random relation, take reflexive transitive closure
    le=[[i==j or random.random()<p*0.5 for j in range(n)] for i in range(n)]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                if le[i][k] and le[k][j]: le[i][j]=True
    return le
def opp(le): n=len(le); return [[le[j][i] for j in range(n)] for i in range(n)]
random.seed(int(__import__('sys').argv[1]))
for trial in range(int(__import__('sys').argv[2])):
    n=random.choice([3,4,4,5])
    le=random_preorder(n)
    a=[count(n,le,m) for m in (1,2)]
    b=[count(n,opp(le),m) for m in (1,2)]
    print(n,a,b,'OK' if a==b else 'DIFF',flush=True)
