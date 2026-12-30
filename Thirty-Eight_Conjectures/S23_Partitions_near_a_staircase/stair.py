import itertools,sys
from fractions import Fraction as F
from sympy import Poly,symbols,QQ,gcd
T=symbols('T')
def MP(nv,edges,q):
    # edges: list of (frozenset, mult); weights of vertices all 1
    es=sorted(set(e for e,_ in edges),key=lambda s:(len(s),sorted(s)))
    mult={}
    for e,m in edges: mult[e]=mult.get(e,0)+m
    U={frozenset()}
    for e in es: U|={u|e for u in U}
    U=sorted(U,key=len)
    c={A:sum(m for e,m in mult.items() if e<=A) for A in U}
    # P(A,B)= prob union of edges in random subset of A equals B; Moebius: prob( B<=S )=q^-|B|
    # prob(union in S >= B)=q^-|B|; so P(A,B)=sum_{C>=B in U,C<=A} mu(B,C) q^-|C|
    q=F(q)
    P={}
    for A in U:
        sub=[B for B in U if B<=A]
        for B in reversed(sub):
            P[A,B]=q**(-len(B))-sum(P[A,C] for C in sub if B<C)
    # rational function: num,den lists
    # use series and Berlekamp-Massey style: linear complexity of a_n over Q => MP (deg denominators) since W proper
    N=2*len(U)+4
    g={A:F(1) for A in U}; seq=[F(1)]
    top=U[-1]
    for n in range(N):
        g={A:sum(P[A,B]*q**c[B]*g[B] for B in U if B<=A) for A in U}
        seq.append(g[top])
    # BM
    C=[F(1)];B=[F(1)];L=0;m=1;b=F(1)
    for n in range(len(seq)):
        d=seq[n]+sum(C[i]*seq[n-i] for i in range(1,L+1) if i<len(C))
        if d==0: m+=1
        else:
            Tt=C[:]
            co=d/b
            C=C+[F(0)]*(len(B)+m-len(C))
            for i,x in enumerate(B): C[i+m]-=co*x
            if 2*L<=n: L=n+1-L;B=Tt;b=d;m=1
            else: m+=1
    chain=all(x<=y or y<=x for x in es for y in es)
    return L,chain,len(U)
if __name__=="__main__":
    from collections import defaultdict
    for q in (2,3,4):
        res=defaultdict(int);ex={}
        for nv in (1,2,3,4):
            subs=[frozenset(s) for r in range(1,nv+1) for s in itertools.combinations(range(nv),r)]
            for k in range(1,4 if nv==4 else 5):
                for es in itertools.combinations_with_replacement(subs,k):
                    L,ch,u=MP(nv,[(e,1) for e in es],q)
                    res[ch,L]+=1; ex.setdefault((ch,L),(nv,[sorted(e) for e in es],u))
        print(q,dict(res)); print(ex)
