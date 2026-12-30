import itertools
def mul(a,b):
    x,s=a;y,t=b;n=len(x)
    z=[0]*n
    for i in range(n): z[s[i]]=y[i]
    return tuple((x[i]+z[i])%2 for i in range(n)),tuple(s[t[i]] for i in range(n))
def gen(gs):
    n=len(gs[0][0]);e=((0,)*n,tuple(range(n)));S={e};fr=[e]
    while fr:
        nf=[]
        for a in fr:
            for g in gs:
                c=mul(a,g)
                if c not in S:S.add(c);nf.append(c)
        fr=nf
    return S
def perm(n,*cyc):
    p=list(range(n))
    for c in cyc:
        for i in range(len(c)): p[c[i]]=c[(i+1)%len(c)]
    return tuple(p)
def vec(n,*i): return tuple(1 if j in i else 0 for j in range(n))
def A(n,trs,lam):
    S=set()
    for x in itertools.product((0,1),repeat=n):
        S.add((x,perm(n,*[t for t,l in zip(trs,lam) if sum(x[i] for i in l)%2])))
    return S
def B(n):
    g=[(vec(n,0),perm(n,(0,1,2,3))),(vec(n,2),perm(n,(1,3)))]
    if n>=6: g.append((vec(n,4),perm(n,(4,5))))
    if n in(5,7): g.append((vec(n,n-1),perm(n)))
    return gen(g)
data={4:([(0,1)],[(0,1,2)]),5:([(0,1),(3,4)],[(2,),(3,4)]),6:([(0,1),(3,4)],[(2,),(5,)]),7:([(0,1),(3,4),(5,6)],[(2,),(3,4),(5,6)])}
for n,(t,l) in data.items():
    a=A(n,t,l);b=B(n)
    cl=all(mul(p,q) in a for p in a for q in a)
    print(n,len(a),cl,len(b),len({x for x,_ in b}),len({x for x,_ in a}),len(a&b))
