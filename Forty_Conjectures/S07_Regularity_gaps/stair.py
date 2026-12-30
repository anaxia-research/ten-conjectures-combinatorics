import sys, heapq
def apery(gens,d):
    # Dijkstra on Z/d with weights gens (excluding d); returns dist and rep (counts)
    INF=float('inf'); dist=[INF]*d; rep=[None]*d
    dist[0]=0; rep[0]=tuple(0 for _ in gens)
    pq=[(0,0)]
    while pq:
        w,c=heapq.heappop(pq)
        if w>dist[c]: continue
        for j,g in enumerate(gens):
            c2=(c+g)%d; w2=w+g
            r=list(rep[c]); r[j]+=1; r=tuple(r)
            if w2<dist[c2] or (w2==dist[c2] and sum(r)<sum(rep[c2])):
                dist[c2]=w2; rep[c2]=r; heapq.heappush(pq,(w2,c2))
    return dist,rep
def info(d,a,b):
    dS,rS=apery([a,b],d); dT,rT=apery([d-a,d-b],d)
    # class of T element v corresponds to u = -v mod d
    pts=set(rS); 
    cm=all(rS[c]==rT[(-c)%d] for c in range(d))
    iS=max(range(d),key=lambda c:dS[c]); iT=max(range(d),key=lambda c:dT[c])
    maxi=max(r[0] for r in rS); maxk=max(r[1] for r in rS)
    print(f"d={d} a={a} b={b} CM={cm} phiS={dS[iS]-d} rep={rS[iS]} phiT={dT[iT]-d} repT={rT[iT]} box i<{maxi+1} k<{maxk+1}")
    # staircase corners
    cols={}
    for r in rS: cols[r[0]]=max(cols.get(r[0],-1),r[1])
    prof=[cols[i] for i in sorted(cols)]
    # compress profile
    comp=[]
    for i,h in enumerate(prof):
        if not comp or comp[-1][1]!=h: comp.append([i,h])
    print("  S-profile (col start, height-1):",comp)
    cols={}
    for r in rT: cols[r[0]]=max(cols.get(r[0],-1),r[1])
    prof=[cols[i] for i in sorted(cols)]
    comp=[]
    for i,h in enumerate(prof):
        if not comp or comp[-1][1]!=h: comp.append([i,h])
    print("  T-profile:",comp)
for t in sys.argv[1:]:
    d,a,b=map(int,t.split(','))
    info(d,a,b)
