"""3-cut complexes of H x K_m, H connected of girth >= 5: predicted Betti numbers of the dual E_3 versus computation."""
import sys,io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from S4a_conjecture_checks import E3,betti,comb
Hs={'star K_{1,3}':(4,[(0,1),(0,2),(0,3)]),'spider':(6,[(0,1),(0,2),(0,3),(3,4),(4,5)]),'C_5 with pendant edge':(6,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,5)]),
'theta graph, girth 5':(8,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,5),(5,6),(6,7),(7,2)]),
'Petersen':(10,[(i,(i+1)%5) for i in range(5)]+[(i,i+5) for i in range(5)]+[(5+i,5+(i+2)%5) for i in range(5)])}
bad=0
for name,(v,E) in Hs.items():
    for m in (2,3,4):
        adj=[0]*(v*m)
        def e(a,b):adj[a]|=1<<b;adj[b]|=1<<a
        for u in range(v):
            for a in range(m):
                for b in range(a+1,m):e(u*m+a,u*m+b)
        for u,w in E:
            for a in range(m):e(u*m+a,w*m+a)
        deg=[sum(u in x for x in E) for u in range(v)]
        pred={1:len(E)-v+1+m*m*(comb(v,2)-len(E))-m*sum(comb(d,2) for d in deg),2:len(E)*comb(m-1,2)}
        pred={i:b for i,b in pred.items() if b}
        B=betti(E3(adj),3);bad+=B!=pred
        print("ok" if B==pred else "MISMATCH",name,"m =",m,B)
print("ALL OK" if not bad else "FAIL")
