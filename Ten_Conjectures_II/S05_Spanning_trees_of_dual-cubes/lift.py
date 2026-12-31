import sys, json
n=int(sys.argv[1]); k=int(sys.argv[2])
import os
T=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),f'Q{n}_{k}.json')))
N=2**n
# inner sets
from collections import Counter
I=[]
for t in T:
    d=Counter(); 
    for u,w in t: d[u]+=1; d[w]+=1
    I.append({v for v in range(N) if d[v]>=2})
assert all(not(I[i]&I[j]) for i in range(k) for j in range(i))
# F_{n+1}: vertex (a,x,y); class0 cluster x? we use: class0 cluster = x, node y (edges flip y); class1 cluster = y, node x
def vid(a,x,y): return (a*N+x)*N+y
G=set()
for x in range(N):
    for y in range(N):
        for j in range(n):
            G.add(frozenset((vid(0,x,y),vid(0,x,y^(1<<j)))))
            G.add(frozenset((vid(1,x,y),vid(1,x^(1<<j),y))))
        G.add(frozenset((vid(0,x,y),vid(1,x,y))))
trees=[]
for i in range(k):
    E=set()
    for x in range(N):  # class0 cluster x: translate tree by x on node y
        for u,w in T[i]: E.add(frozenset((vid(0,x,u^x),vid(0,x,w^x))))
    for y in range(N):
        for u,w in T[i]: E.add(frozenset((vid(1,u^y,y),vid(1,w^y,y))))
    # spanning tree of H(I_i) on cluster nodes L_x, R_y via BFS
    seen={('L',0)}; st=[('L',0)]
    while st:
        s,c=st.pop()
        for d in I[i]:
            if s=='L': nb=('R',c^d); x,y=c,c^d
            else: nb=('L',c^d); x,y=c^d,c
            if nb not in seen:
                seen.add(nb); st.append(nb); E.add(frozenset((vid(0,x,y),vid(1,x,y))))
    assert len(seen)==2*N, ('H not connected',i)
    trees.append(E)
V=2*N*N
ok=True
for i,E in enumerate(trees):
    assert E<=G
    # spanning tree check
    if len(E)!=V-1: ok=False; print('size',i,len(E))
    par=list(range(V))
    def f(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for e in E:
        a,b=tuple(e); ra,rb=f(a),f(b)
        if ra==rb: ok=False; print('cycle'); break
        par[ra]=rb
for i in range(k):
    for j in range(i): 
        if trees[i]&trees[j]: ok=False; print('overlap')
deg=[Counter() for _ in range(k)]
for i,E in enumerate(trees):
    for e in E:
        for v in e: deg[i][v]+=1
bad=sum(1 for v in range(V) if sum(1 for i in range(k) if deg[i][v]>=2)>1)
print('F_%d: vertices %d, edges %d, trees ok=%s, vertices inner in two trees=%d'%(n+1,V,len(G),ok,bad))
print('inner set sizes',[len(s) for s in I])
