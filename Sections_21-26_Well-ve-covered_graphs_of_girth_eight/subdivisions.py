import itertools, sys
sys.path.insert(0,'.')
from collections import deque
def girth(adj,n):
    g=99
    for s in range(n):
        d={s:0}; par={s:-1}; dq=deque([s])
        while dq:
            x=dq.popleft()
            for y in adj[x]:
                if y not in d: d[y]=d[x]+1; par[y]=x; dq.append(y)
                elif par[x]!=y: g=min(g,d[x]+d[y]+1)
    return g
def build(core_n, core_edges, lens):
    n=core_n; E=[]
    for (u,v),L in zip(core_edges,lens):
        prev=u
        for i in range(L-1):
            E.append((prev,n)); prev=n; n+=1
        E.append((prev,v))
    return n,E
cores={'theta':(2,[(0,1),(0,1),(0,1)]),'K4':(4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]),
 'dumbbell':(2,[(0,0),(0,1),(1,1)]),'K23':(5,[(0,2),(0,3),(0,4),(1,2),(1,3),(1,4)]),
 'fig8':(1,[(0,0),(0,0)]),'theta4':(2,[(0,1)]*4)}
maxn=int(sys.argv[1])
for name,(cn,ce) in cores.items():
    m=len(ce)
    for lens in itertools.product(range(1,10),repeat=m):
        if any(L<3 for (u,v),L in zip(ce,lens) if u==v): continue
        n,E=build(cn,ce,lens)
        if n>maxn: continue
        adj=[set() for _ in range(n)]
        ok=True
        for u,v in E:
            if v in adj[u] or u==v: ok=False
            adj[u].add(v); adj[v].add(u)
        if not ok: continue
        if girth(adj,n)!=8: continue
        print(n,len(E),' '.join(f'{u} {v}' for u,v in E),'#',name,lens)
