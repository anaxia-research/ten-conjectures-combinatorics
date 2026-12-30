import networkx as nx, itertools
from networkx.generators.atlas import graph_atlas_g
def phi(G):
    t=0; tau={}
    for u,v in G.edges():
        c=len(set(G[u])&set(G[v])); tau[frozenset((u,v))]=c
    t=sum(tau.values())//3
    e=G.number_of_edges(); eT=sum(1 for c in tau.values() if c>0)
    return e+eT-2*t, e, eT, t
best={}
for G in graph_atlas_g():
    n=G.number_of_nodes()
    if n==0: continue
    p=phi(G)
    best.setdefault(n,[]).append((p,G))
for n in sorted(best):
    m=max(p[0] for p,G in best[n])
    ex=[(p,G) for p,G in best[n] if p[0]==m]
    print("n",n,"max",m,"(n+1)^2/4",(n+1)**2/4,"#ext",len(ex))
    for p,G in ex:
        print("   e,eT,t",p[1:],"degs",sorted(d for _,d in G.degree()),"edges",sorted(G.edges()))
