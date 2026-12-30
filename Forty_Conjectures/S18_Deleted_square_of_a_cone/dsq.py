# Homology of the simplicial deleted product (CK)^2_Delta of the cone over a simplicial graph K,
# and of K^2_Delta, over F_p for several p (torsion check), plus Euler characteristic.
import itertools, sys
def cone_complex(V,E):
    c='c'
    S=[(v,) for v in V]+[(c,)]
    S+= [tuple(sorted(e,key=str)) for e in E]+[tuple(sorted((c,v),key=str)) for v in V]
    S+= [tuple(sorted((c,)+tuple(e),key=str)) for e in E]
    return S
def graph_complex(V,E):
    return [(v,) for v in V]+[tuple(sorted(e,key=str)) for e in E]
def faces(s):
    return [((-1)**i, s[:i]+s[i+1:]) for i in range(len(s))] if len(s)>1 else []
def deleted_product(S):
    cells=[(a,b) for a in S for b in S if not set(a)&set(b)]
    bydim={}
    for a,b in cells: bydim.setdefault(len(a)+len(b)-2,[]).append((a,b))
    return bydim
def bdry(cell):
    a,b=cell; out=[]
    for s,f in faces(a): out.append((s,(f,b)))
    da=len(a)-1
    for s,f in faces(b): out.append((s*(-1)**da,(a,f)))
    return out
def rank_mod(rows,p):
    # rows: list of dict col->val ; gaussian elimination mod p
    piv={}; r=0
    for row in rows:
        row={k:v%p for k,v in row.items() if v%p}
        while row:
            k=min(row)
            if k in piv:
                prow=piv[k]; f=row[k]*pow(prow[k],p-2,p)%p
                for kk,vv in prow.items():
                    row[kk]=(row.get(kk,0)-f*vv)%p
                    if row[kk]==0: del row[kk]
            else:
                piv[k]=row; r+=1; break
    return r
def homology_ranks(bydim,p):
    maxd=max(bydim); idx={d:{c:i for i,c in enumerate(bydim[d])} for d in bydim}
    rk={}
    for d in range(1,maxd+1):
        rows=[]
        for c in bydim.get(d,[]):
            row={}
            for s,f in bdry(c):
                j=idx[d-1][f]; row[j]=row.get(j,0)+s
            rows.append(row)
        rk[d]=rank_mod(rows,p)
    betti=[]
    for d in range(0,maxd+1):
        n=len(bydim.get(d,[])); betti.append(n-rk.get(d,0)-rk.get(d+1,0))
    return betti
def run(name,V,E,primes=(2,3,5,7,1000003)):
    for label,S in (('Gamma^2',graph_complex(V,E)),('(CGamma)^2',cone_complex(V,E))):
        bd=deleted_product(S)
        if not bd: print(f'{name:12s} {label:11s} empty'); continue
        res={p:homology_ranks(bd,p) for p in primes}
        chi=sum((-1)**d*len(bd[d]) for d in bd)
        same=all(res[p]==res[primes[-1]] for p in primes)
        print(f'{name:12s} {label:11s} cells={sum(len(x) for x in bd.values()):6d} chi={chi:5d} betti(Q)={res[primes[-1]]} torsion-free(p<=7)={same}')
def K(n): V=list(range(n)); return V,[(i,j) for i in range(n) for j in range(i+1,n)]
def Kmn(m,n): V=list(range(m+n)); return V,[(i,m+j) for i in range(m) for j in range(n)]
def subdivide(V,E):
    V2=list(V); E2=[]
    for (a,b) in E:
        m=f'm{a}_{b}'; V2.append(m); E2+= [(a,m),(m,b)]
    return V2,E2
pet_V=list(range(10)); pet_E=[(i,(i+1)%5) for i in range(5)]+[(5+i,5+(i+2)%5) for i in range(5)]+[(i,i+5) for i in range(5)]
if __name__=='__main__':
    run('K4',*K(4)); run('K5',*K(5)); run('K6',*K(6)); run('K33',*Kmn(3,3)); run('K23',*Kmn(2,3))
    run('Petersen',pet_V,pet_E)
    run('theta(sub)',*subdivide([0,1,2,3],[(0,1),(1,2),(2,3),(3,0),(0,2)]))
    run('tripod',[0,1,2,3],[(0,1),(0,2),(0,3)])
    run('K4(sub)',*subdivide(*K(4)))
