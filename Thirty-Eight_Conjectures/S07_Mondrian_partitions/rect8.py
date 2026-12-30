# Verify the anisotropic seven-rectangle Mondrian family: canvas 15q x 42q, defect 8|p^2-19q^2|
def rects(p,q):
    a,b,c,W=7*q-p,6*q,7*q+p,15*q
    d,e,f,H=2*(8*q-p),2*(13*q-p),3*(7*q+p),42*q
    assert 0<a<b<c<W and 0<d<e<f<H
    R=[(a,W,0,d),(0,a,0,f),(0,c,f,H),(c,W,e,H),(b,W,d,e),(a,b,d,f),(b,c,e,f)]
    return W,H,R
def check(p,q):
    W,H,R=rects(p,q)
    # exact tiling check: total area and pairwise interior-disjointness
    tot=sum((x1-x0)*(y1-y0) for x0,x1,y0,y1 in R)
    assert tot==W*H
    for i in range(7):
        for j in range(i+1,7):
            A,B=R[i],R[j]
            ox=min(A[1],B[1])-max(A[0],B[0]); oy=min(A[3],B[3])-max(A[2],B[2])
            assert not(ox>0 and oy>0)
    for x0,x1,y0,y1 in R: assert 0<=x0<x1<=W and 0<=y0<y1<=H
    shapes=[tuple(sorted((x1-x0,y1-y0))) for x0,x1,y0,y1 in R]
    assert len(set(shapes))==7
    areas=[(x1-x0)*(y1-y0) for x0,x1,y0,y1 in R]
    return W,H,shapes,areas,max(areas)-min(areas)
p,q=170,39
for j in range(6):
    W,H,sh,ar,df=check(p,q)
    print(j,(p,q),'E=',p*p-19*q*q,'canvas',W,'x',H,'defect',df, sh if j<2 else '', ar if j<2 else '')
    p,q=170*p+741*q,39*p+170*q
