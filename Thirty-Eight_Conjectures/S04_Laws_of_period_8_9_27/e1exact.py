import os, sys, pickle; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
d=pickle.load(open(os.path.join(HERE,'e1g.pkl'),'rb'))
Gam=d['Gam']; MOD=2**5   # e1g used K=6 -> Gam mod 64
L=len(Gam)
# integer polys as lists
def pm(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def pa(a,b):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
A={1:[1,1],2:[0,0,0,1,1],3:[1,1],4:[0,1,1]}
q={-1:[0],0:[1]}
for j in range(1,60):
    q[j]=pa(pm(A[(j-1)%4+1],q[j-1]),q[j-2])
dd={1:1,2:4,3:1,4:2}
bad=0;tot=0
for j in range(0,56):
    Q=q[j]; s=len(Q)-1
    while Q[s]==0: s-=1
    dj=dd[(j)%4+1]  # a_{j+1}
    Q2=pm(Q,Q)
    for i in range(0,dj-1):
        # <z^i Q^2, x Gamma> = sum_m (Q2)_m (xGam)_{m+i+1} = sum_m Q2_m Gam_{m+i}
        if len(Q2)+i>=L: continue
        val=sum(Q2[m]*Gam[m+i] for m in range(len(Q2)))%MOD
        tot+=1
        if val: bad+=1
print('exact orthogonality <z^i Q^2, xGamma> = 0 mod 32 for i<=d-2:',bad==0,'checks',tot)
