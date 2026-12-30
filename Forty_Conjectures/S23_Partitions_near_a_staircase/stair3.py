import sys,random; sys.argv=['x']
exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'stair.py')).read().split("if __name__")[0])
random.seed(5)
def test(nv,edges,q):
    # edges: list of (frozenset,mult), union covers; vertices weights via blow-up: vertex i has weight w -> replaced
    m=sum(k for _,k in edges)
    U={frozenset()}
    for e,_ in edges: U|={u|e for u in U}
    top=max(U,key=len); 
    return U,m,top
def Zval(d,edges,q):
    # sum_S (q-1)^{|S^c|} q^{c(S)}
    Z=0
    for r in range(1<<d):
        S=frozenset(i for i in range(d) if r>>i&1)
        Z+=(q-1)**(d-len(S))*q**sum(k for e,k in edges if e<=S)
    return Z
cnt=0;hits=0;hitsany=0;minMP={}
from collections import Counter
mp=Counter()
for trial in range(30000):
    d=random.randint(2,6); ne=random.randint(2,4); q=random.choice([2,2,3,4])
    edges=[(frozenset(i for i in range(d) if random.random()<random.choice([.3,.5,.7])),random.randint(1,4)) for _ in range(ne)]
    edges=[(e,k) for e,k in edges if e]
    if len(edges)<2: continue
    U,m,top=test(d,edges,q)
    if len(top)<d: continue
    es=[e for e,_ in edges]
    if all(x<=y or y<=x for x in es for y in es): continue
    h=sorted([sum(k for e,k in edges if e<=A)-len(A) for A in U],reverse=True)
    if h[0]==h[1] and h.count(h[0])>2: pass
    a,b=h[0],h[1]
    Z=Zval(d,edges,q)
    cnt+=1
    if F(Z)==F(q)**(a+d)+F(q)**(b+d)-F(q)**(a+b+d-m): hits+=1; print('HIT',d,[(sorted(e),k) for e,k in edges],q,a,b)
    L,ch,u=MP(d,edges,q); mp[L]+=1
print(cnt,hits,mp)
