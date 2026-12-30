import sys; sys.argv=['x']
exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'stair.py')).read().split("if __name__")[0])
def seq(nv,edges,q,N):
    es=sorted(set(edges),key=lambda s:(len(s),sorted(s)))
    U={frozenset()}
    for e in es: U|={u|e for u in U}
    U=sorted(U,key=len); q=F(q)
    c={A:sum(1 for e in edges if e<=A) for A in U}
    P={}
    for A in U:
        sub=[B for B in U if B<=A]
        for B in reversed(sub): P[A,B]=q**(-len(B))-sum(P[A,C] for C in sub if B<C)
    g={A:F(1) for A in U}; s=[F(1)]
    for n in range(N):
        g={A:sum(P[A,B]*q**c[B]*g[B] for B in U if B<=A) for A in U}; s.append(g[U[-1]])
    return s,len(U)
from collections import Counter
for q in (F(3,2),2,3,5):
    cn=Counter(); ex={}
    for nv in (1,2,3,4):
        subs=[frozenset(s) for r in range(1,nv+1) for s in itertools.combinations(range(nv),r)]
        for k in range(1,4 if nv==4 else 6):
            for es in itertools.combinations_with_replacement(subs,k):
                a,u=seq(nv,list(es),q,6)
                K=lambda i,j:a[i]*a[j]-a[i+j]
                H=K(1,1)*K(2,2)-K(1,2)**2
                sg=(H>0)-(H<0)
                key=(u if u<3 else 3,sg)
                cn[key]+=1; ex.setdefault(key,(nv,[sorted(e) for e in es]))
    print(q,cn,ex)
