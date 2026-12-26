import sys, itertools, numpy as np, networkx as nx
from fractions import Fraction
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from abar import abar
def mpoly(G):
    n=G.number_of_nodes(); c=[0]*(n+1)
    for k in range(0,n//2+1):
        cnt=sum(1 for M in itertools.combinations(G.edges(),k) if len({x for e in M for x in e})==2*k)
        c[n-2*k]=(-1)**k*cnt
    return c
def lam_range(G):
    n=G.number_of_nodes(); seen={}; lo,hi=9,0
    for lab in itertools.permutations(range(n)):
        key=tuple(np.sign(lab[v]-lab[u]) for u,v in G.edges())
        if key in seen: continue
        H=np.zeros((n,n),complex)
        for (u,v),s in zip(G.edges(),key): H[u,v]=1j*s; H[v,u]=-1j*s
        m=np.max(np.linalg.eigvalsh(H)); seen[key]=m; lo=min(lo,m); hi=max(hi,m)
    return lo,hi,len(seen)
mr=lambda c: max(np.roots([float(x) for x in reversed(c)]).real)
G_list=[('C_4',nx.cycle_graph(4)),('C_6',nx.cycle_graph(6)),('K_4',nx.complete_graph(4)),('K_{2,3}',nx.complete_bipartite_graph(2,3)),('W_5',nx.wheel_graph(5)),('K_{3,3}',nx.complete_bipartite_graph(3,3)),('Q_3',nx.convert_node_labels_to_integers(nx.hypercube_graph(3))),('K_{4,4}',nx.complete_bipartite_graph(4,4))]
for name,G in G_list:
    G=nx.convert_node_labels_to_integers(G); n=G.number_of_nodes(); D=max(d for _,d in G.degree())
    a=abar(G); b=[(-1)**k*a[n-2*k] for k in range(n//2+1)]
    lo,hi,no=lam_range(G)
    print(name,'| b_k:',' , '.join(str(x) for x in b),'| maxroot A %.4f | maxroot M %.4f | min lam %.4f | max lam %.4f | orient %d | 2sqrt %.4f'%(mr(a),mr(mpoly(G)),lo,hi,no,2*np.sqrt(D-1)))
