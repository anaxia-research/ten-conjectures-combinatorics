import sys, itertools; sys.path.insert(0,'.')
from st import P, dist, stair
def quads(u):
    for c in itertools.product(range(u+1),repeat=4):
        if sum(c)!=u: continue
        for a in P(c[0]):
            for b in P(c[1]):
                for e in P(c[2]):
                    for f in P(c[3]): yield (a,b,e,f)
def verts(fam,k,h):
    out=[]
    for j in range(-k-2,k+2):
        if fam=='sq': a,b=k+j,k-1-j; u=h-j*(j+1)
        else: a,b=k+j,k-j; u=h-j*j
        if a<0 or b<0 or u<0: continue
        for Q in quads(u):
            P1,P2,P3,P4=Q
            if (a==0 and (P1 or P2)) or (b==0 and (P3 or P4)): continue
            U=stair(a,P1,P2) if a>0 else (); V=stair(b,P3,P4) if b>0 else ()
            out.append(((j,)+Q,U,V))
    return out
def edges(vs):
    E=set()
    for x,y in itertools.combinations(vs,2):
        if abs(sum(x[1])-sum(y[1]))>1: continue
        if dist(x[1],y[1])+dist(x[2],y[2])==2: E.add(frozenset((x[0],y[0])))
    return E
if __name__=='__main__':
    fam=sys.argv[1]; hs=range(int(sys.argv[2]),int(sys.argv[3])); extra=int(sys.argv[4])
    for h in hs:
        k0 = h+1 if fam=='sq' else max(h,1)
        res={}
        for k in range(k0,k0+extra):
            vs=verts(fam,k,h); E=edges(vs); res[k]=(frozenset(v[0] for v in vs),frozenset(E))
        ks=sorted(res)
        st=[k for k in ks if all(res[k2]==res[k] for k2 in ks if k2>=k)][0]
        print(fam,h,[(k,len(res[k][0]),len(res[k][1])) for k in ks],'stable from',st, flush=True)
