import itertools,sys
n=int(sys.argv[1])
# element (x,s): (x,s)(y,t)=(x+s(y), s t)  s as tuple s[i]=image; s(y)_{s[i]}=y_i
perms=list(itertools.permutations(range(n)))
def act(s,y):
    r=0
    for i in range(n):
        if y>>i&1: r|=1<<s[i]
    return r
def mul(a,b): return (a[0]^act(a[1],b[0]), tuple(a[1][b[1][i]] for i in range(n)))
ID=(0,tuple(range(n)))
def gen(gs,limit):
    S={ID}; fr=[ID]
    supp={0}
    while fr:
        nf=[]
        for a in fr:
            for g in gs:
                c=mul(a,g)
                if c not in S:
                    if c[0] in supp: return None
                    S.add(c);supp.add(c[0]);nf.append(c)
                    if len(S)>limit: return None
        fr=nf
    return frozenset(S)
els=[(x,s) for x in range(1,1<<n) for s in perms]
# build all nondegenerate 2-subgroups level by level up to order 2^n
level={frozenset([ID])}
for k in range(n):
    nx=set()
    for S in level:
        supp={a[0] for a in S}
        for g in els:
            if g[0] in supp: continue
            # index 2 extension: g normalizes S and g^2 in S
            if mul(g,g) not in S: continue
            T=gen(list(S)+[g],2*len(S)) if len(S)>1 else gen([g],2)
            if T and len(T)==2*len(S): nx.add(T)
    level=nx; print(k+1,len(level),flush=True)
L=list(level)
pairs=[(A,B) for A,B in itertools.combinations(L,2) if len(A&B)==1]
print('trivial pairs',len(pairs))
from collections import Counter
for A,B in pairs[:3]:
    for C in (A,B):
        d=dict(C); print({format(x,'0%db'%n)[::-1]:s for x,s in sorted(d.items())})
        def order(a):
            k=1;b=a
            while b!=ID: b=mul(b,a);k+=1
            return k
        print(Counter(order(a) for a in C))
