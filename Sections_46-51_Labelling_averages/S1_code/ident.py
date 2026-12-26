import itertools, random, sympy as sp
random.seed(1)
V=3; Ns=[2,3,2]
idx=[(v,a) for v in range(V) for a in range(Ns[v])]
K=len(idx)
M=sp.zeros(K,K)
for i in range(K):
    M[i,i]=random.randint(-3,3)
    for j in range(i+1,K):
        z=random.randint(-3,3)+sp.I*random.randint(-3,3); M[i,j]=z; M[j,i]=sp.conjugate(z)
p=[[sp.Rational(random.randint(1,5)) for a in range(Ns[v])] for v in range(V)]
p=[[x/sum(pv) for x in pv] for pv in p]
ys=sp.symbols('y0:%d'%V)
Yp=sp.diag(*[ys[v]/p[v][a] for (v,a) in idx])
F=sp.expand((Yp-M).det(method='berkowitz'))
G=F
for v in range(V): G=sp.diff(G,ys[v],Ns[v]-1)
G=sp.expand(G.subs({ys[v]:ys[v]/Ns[v] for v in range(V)},simultaneous=True))
E=0
for al in itertools.product(*[range(n) for n in Ns]):
    rows=[idx.index((v,al[v])) for v in range(V)]
    w=sp.prod([p[v][al[v]] for v in range(V)])
    E+=w*(sp.diag(*ys)-M.extract(rows,rows)).det()
E=sp.expand(E)
ratio=sp.simplify(G/E)
print('G/E =',ratio, ' constant:', ratio.free_symbols==set())
