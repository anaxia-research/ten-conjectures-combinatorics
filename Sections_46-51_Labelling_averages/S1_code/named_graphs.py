# Exact real-rootedness (exact real-root isolation in sympy) for named graphs.
import os, sys, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from abar import abar, realrooted_exact
graphs = [('C4', nx.cycle_graph(4)), ('K4,4', nx.complete_bipartite_graph(4, 4)),
          ('Q3', nx.hypercube_graph(3)), ('K3,3', nx.complete_bipartite_graph(3, 3)),
          ('Petersen', nx.petersen_graph()), ('K6', nx.complete_graph(6)),
          ('grid3x3', nx.grid_2d_graph(3, 3)), ('Q4', nx.hypercube_graph(4)),
          ('K5,5', nx.complete_bipartite_graph(5, 5))]
for name, G in graphs:
    c = abar(G)
    ok, nreal, deg = realrooted_exact(c)
    print(name, 'coefficients (low->high):', [str(x) for x in c])
    print('   real roots with multiplicity:', nreal, 'degree:', deg, 'ALL REAL' if ok else 'NOT ALL REAL')
