import itertools, numpy as np, networkx as nx, sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from abar import abar
from math import factorial
def H_lab(lab,G,n):
    H=np.zeros((n,n),complex)
    for u,v in G.edges():
        s=np.sign(lab[v]-lab[u]); H[u,v]=1j*s; H[v,u]=-1j*s
    return H
def maxroot(c): return max(np.roots([float(x) for x in reversed(c)]).real)
rng=np.random.default_rng(3)
# (1) tie-free finite model labels n*a+v: real-rootedness + convex combos of children at each level (interlacing family)
def tiefree_check(G,N):
    n=G.number_of_nodes()
    worst=0
    def polyof(prefix):
        acc=np.zeros(n+1)
        for rest in itertools.product(range(N),repeat=n-len(prefix)):
            a=list(prefix)+list(rest); lab=[n*a[v]+v for v in range(n)]
            acc+=np.real(np.poly(np.linalg.eigvalsh(H_lab(lab,G,n))))
        return acc/N**(n-len(prefix))
    def node(prefix):
        nonlocal worst
        if len(prefix)==n: return
        ch=[polyof(prefix+(a,)) for a in range(N)]
        for _ in range(30):
            w=rng.dirichlet(np.ones(N)); q=sum(wi*c for wi,c in zip(w,ch))
            worst=max(worst,np.max(np.abs(np.roots(q).imag)))
        for a in range(N): node(prefix+(a,))
    node(())
    return worst
for G in [nx.cycle_graph(4), nx.complete_graph(4), nx.cycle_graph(5)]:
    print('tiefree', G.number_of_nodes(), G.number_of_edges(), 'max|Im| over convex combos:', tiefree_check(G,3))
# (2) deletion interlacing and maxroot vs 2sqrt(D-1), plus min over labellings of lambda_max
def interlaces(q,p):
    rp=np.sort(np.roots(p[::-1]).real); rq=np.sort(np.roots(q[::-1]).real)
    return all(rp[i]-1e-9<=rq[i]<=rp[i+1]+1e-9 for i in range(len(rq)))
graphs=[('Pet',nx.petersen_graph()),('Q3',nx.hypercube_graph(3)),('K4',nx.complete_graph(4)),('K33',nx.complete_bipartite_graph(3,3))]
for i in range(6): graphs.append(('rr3_%d'%i,nx.random_regular_graph(3,10,seed=i)))
for i in range(3): graphs.append(('rr4_%d'%i,nx.random_regular_graph(4,8,seed=i)))
for name,G in graphs:
    G=nx.convert_node_labels_to_integers(G); n=G.number_of_nodes(); D=max(d for _,d in G.degree())
    c=[float(x) for x in abar(G)]
    ok=all(interlaces(np.array([float(x) for x in abar(G.subgraph([u for u in G if u!=v]).copy())]),np.array(c)) for v in G)
    mr=maxroot(abar(G)); mm=maxroot([float(x) for x in nx.polynomials.matching_polynomial(G).all_coeffs()[::-1]]) if False else None
    # min over random labellings of lambda_max
    best=min(np.max(np.linalg.eigvalsh(H_lab(rng.permutation(n),G,n))) for _ in range(3000))
    print(name,'n',n,'D',D,'interlace',ok,'maxroot Abar %.4f'%mr,'2sqrt(D-1) %.4f'%(2*np.sqrt(D-1)),'best lam_max (3000 samples) %.4f'%best)
