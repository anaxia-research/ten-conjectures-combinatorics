import random, itertools
def sparse_ok(n,E,a,b):
    adj=set(E)
    for r in range(2,n+1):
        for X in itertools.combinations(range(n),r):
            S=set(X); c=sum(1 for (u,v) in E if u in S and v in S)
            if c>a*r-b: return False
    return True
def greedy(n,a,b,rng):
    pairs=[(u,v) for u in range(n) for v in range(u+1,n)]; rng.shuffle(pairs)
    E=[]
    for p in pairs:
        if sparse_ok(n,E+[p],a,b): E.append(p)
    return E
rng=random.Random(5)
for k in (1,2,3):
    a,b=k+1,k+2
    for n in range(2*k+2, 2*k+5):
        if n>9: continue
        sizes=set(len(greedy(n,a,b,rng)) for _ in range(12))
        print("k",k,"n",n,"maximal sizes",sizes,"predicted",(k+1)*(n-1)-1)
