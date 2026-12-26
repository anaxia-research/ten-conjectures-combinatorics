import sys, itertools, numpy as np, networkx as nx
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from abar import abar
def brute(G):
    n=G.number_of_nodes(); acc=np.zeros(n+1)
    for lab in itertools.permutations(range(n)):
        H=np.zeros((n,n),complex)
        for u,v in G.edges():
            s=np.sign(lab[v]-lab[u]); H[u,v]=1j*s; H[v,u]=-1j*s
        acc+=np.real(np.poly(np.linalg.eigvalsh(H)))
    return acc/np.math.factorial(n) if hasattr(np,'math') else acc/__import__('math').factorial(n)
worst=0;cnt=0
for line in sys.stdin:
    G=nx.from_graph6_bytes(line.strip().encode())
    a=np.array([float(x) for x in reversed(abar(G))])
    worst=max(worst,np.max(np.abs(a-brute(G)))); cnt+=1
print('graphs',cnt,'max coefficient difference',worst)
