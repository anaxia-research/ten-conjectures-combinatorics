import sys, itertools, json
from ortools.sat.python import cp_model
n=int(sys.argv[1]); k=int(sys.argv[2])
V=list(range(2**n)); E=[(u,u^(1<<j)) for u in V for j in range(n) if u<u^(1<<j)]
m=cp_model.CpModel()
x={(e,i):m.NewBoolVar('') for e in range(len(E)) for i in range(k)}
inn={(v,i):m.NewBoolVar('') for v in V for i in range(k)}
for e in range(len(E)): m.Add(sum(x[e,i] for i in range(k))<=1)
N=len(V)
for i in range(k):
    m.Add(sum(x[e,i] for e in range(len(E)))==N-1)
    f={}
    for e,(u,w) in enumerate(E):
        f[e,0]=m.NewIntVar(0,N-1,''); f[e,1]=m.NewIntVar(0,N-1,'')
        m.Add(f[e,0]<=(N-1)*x[e,i]); m.Add(f[e,1]<=(N-1)*x[e,i])
    for v in V:
        out=sum(f[e,0] for e,(a,b) in enumerate(E) if a==v)+sum(f[e,1] for e,(a,b) in enumerate(E) if b==v)
        inc=sum(f[e,1] for e,(a,b) in enumerate(E) if a==v)+sum(f[e,0] for e,(a,b) in enumerate(E) if b==v)
        if v==0: m.Add(out-inc==N-1)
        else: m.Add(inc-out==1)
        deg=sum(x[e,i] for e,(a,b) in enumerate(E) if v in (a,b))
        m.Add(deg<=1+n*inn[v,i])
for v in V: m.Add(sum(inn[v,i] for i in range(k))<=1)
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=float(sys.argv[3]); s.parameters.num_workers=8
r=s.Solve(m); print(s.StatusName(r))
if r in (cp_model.OPTIMAL,cp_model.FEASIBLE):
    T=[[E[e] for e in range(len(E)) if s.Value(x[e,i])] for i in range(k)]
    json.dump(T,open(f'Q{n}_{k}.json','w')); print('saved')
