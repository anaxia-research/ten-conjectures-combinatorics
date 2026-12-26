import sys, numpy as np, networkx as nx
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from abar import abar, realrooted_exact
cnt=0;bad=0
for line in sys.stdin:
    G=nx.from_graph6_bytes(line.strip().encode())
    c=abar(G); cnt+=1
    r=np.roots([float(x) for x in reversed(c)])
    if np.max(np.abs(r.imag))>1e-7:
        ok,nr,d=realrooted_exact(c)
        if not ok: bad+=1; print('NONREAL',line.strip(),nr,d,flush=True)
print('graphs',cnt,'nonreal',bad,flush=True)
