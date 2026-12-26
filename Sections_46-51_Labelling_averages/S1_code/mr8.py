import sys, numpy as np, networkx as nx
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from abar import abar
worst=-9; wg=None; cnt=0
for line in sys.stdin:
    G=nx.from_graph6_bytes(line.strip().encode()); D=max(d for _,d in G.degree())
    if D<2: continue
    r=max(np.roots([float(x) for x in reversed(abar(G))]).real)
    gap=r-2*np.sqrt(D-1); cnt+=1
    if gap>worst: worst=gap; wg=(line.strip(),D,r)
print('graphs',cnt,'max (maxroot-2sqrt(D-1))',worst,wg)
