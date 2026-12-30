import random, itertools
from networkx.generators.atlas import graph_atlas_g
def check(n,A):
    tau={}
    for u in range(n):
        for v in A[u]:
            if u<v: tau[(u,v)]=len(A[u]&A[v])
    T=lambda u,v: tau[(min(u,v),max(u,v))]
    t=sum(tau.values())//3; e=len(tau); eT=sum(1 for c in tau.values() if c>0)
    Phi=e+eT-2*t
    i=[sum(1 for x in A[u] if T(u,x)>0) for u in range(n)]
    ok=True
    for v in range(n):
        Cp=[u for u in range(n) if u!=v and u not in A[v]]
        rhs=len(A[v])+i[v]+sum(len(A[u]) for u in Cp)
        if Phi>rhs: ok=False
    D=max(len(a) for a in A) if n else 0
    return ok and Phi<=D*(n+1-D)
bad=0
for G in graph_atlas_g():
    n=G.number_of_nodes(); A=[set(G[u]) for u in range(n)]
    if not check(n,A): bad+=1
print("atlas bad",bad)
random.seed(3)
for trial in range(3000):
    n=random.randint(3,16); p=random.random()
    A=[set() for _ in range(n)]
    for u in range(n):
        for v in range(u+1,n):
            if random.random()<p: A[u].add(v);A[v].add(u)
    if not check(n,A): bad+=1
print("total bad",bad)
