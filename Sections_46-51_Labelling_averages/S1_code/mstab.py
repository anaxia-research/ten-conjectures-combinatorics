import sys, itertools, numpy as np, networkx as nx
from fractions import Fraction
from math import factorial
def edet_avg(S, adj):
    # E over orders of S of det(B_S)
    S=list(S); k=len(S)
    if k==0: return 1.0
    if k%2: return 0.0
    tot=0.0
    idx={v:i for i,v in enumerate(S)}
    for perm in itertools.permutations(range(k)):
        B=np.zeros((k,k))
        for a in range(k):
            for b in range(a+1,k):
                if adj[S[a]][S[b]]:
                    s=1 if perm[a]<perm[b] else -1
                    B[a,b]=s;B[b,a]=-s
        tot+=np.linalg.det(B)
    return tot/factorial(k)
def coeffs(G):
    n=G.number_of_nodes(); adj=nx.to_numpy_array(G,dtype=int)
    C={}
    for k in range(0,n+1,2):
        for S in itertools.combinations(range(n),k):
            C[frozenset(S)]=(-1)**(k//2)*edet_avg(S,adj)
    return C
def evalf(C,n,x,fixed=None):
    # f(x)=sum_S c_S prod_{v not in S} x_v ; fixed: dict v->'d' derivative (sets x_v coefficient)
    tot=0.0
    for S,c in C.items():
        if c==0: continue
        t=c
        for v in range(n):
            if fixed and v in fixed:
                # derivative wrt x_v: need v not in S
                if v in S: t=0;break
            else:
                if v not in S: t*=x[v]
        tot+=t
    return tot
def check(G,trials=300,rng=np.random.default_rng(1)):
    n=G.number_of_nodes(); C=coeffs(G)
    worst=1e9
    for _ in range(trials):
        x=rng.normal(size=n)*rng.choice([0.3,1,3])
        for i in range(n):
            for j in range(i+1,n):
                f=evalf(C,n,x); fi=evalf(C,n,x,{i}); fj=evalf(C,n,x,{j}); fij=evalf(C,n,x,{i,j})
                d=fi*fj-f*fij
                worst=min(worst,d)
    return worst
for line in sys.stdin:
    G=nx.convert_node_labels_to_integers(nx.from_graph6_bytes(line.strip().encode()))
    # only graphs with even cycles matter
    w=check(G)
    if w< -1e-9: print('VIOL',line.strip(),w)
print('done: no Rayleigh violation printed above means none found')
