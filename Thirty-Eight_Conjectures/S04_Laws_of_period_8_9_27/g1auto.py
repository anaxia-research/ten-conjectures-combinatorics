import os
import sys,pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
p=3; MOD=9
rho=[1,0,-2,2,0,2]; r=len(rho)-1
d=pickle.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'g1cf.pkl'),'rb')); pq=d['pq']; a=d['a']
def trim(f):
    f=[c%p for c in f]
    while f and f[-1]==0: f.pop()
    return f
def padd(f,g):
    n=max(len(f),len(g)); return trim([(f[i] if i<len(f) else 0)+(g[i] if i<len(g) else 0) for i in range(n)])
def pmul(f,g):
    if not f or not g: return []
    r_=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        if x:
            for j,y in enumerate(g): r_[i+j]+=x*y
    return trim(r_)
def psc(f,c): return trim([c*x for x in f])
def deg(f): return len(f)-1
# ---- exact periodicity of CF via quadratic tracking ----
# u^2 = z^3/rhot, rhot = reversed rho mod 3 ; zeta1=1/u : z^3 zeta^2 - rhot = 0
rhot=trim([rho[r-i] for i in range(r+1)])
A=[0,0,0,1]; B=[]; C=psc(rhot,-1)
trip=[(A,B,C)]
for j in range(14):
    aj=pq[j]
    A2=padd(padd(pmul(A,pmul(aj,aj)),pmul(B,aj)),C)
    B2=padd(psc(pmul(A,aj),2),B)
    C2=A
    A,B,C=A2,B2,C2
    trip.append((A,B,C))
def same(t1,t2):
    for s in (1,2):
        if all(trim(x)==trim(psc(y,s)) for x,y in zip(t1,t2)): return True
    return False
print('triple(1) == triple(7) up to scalar:',same(trip[1],trip[7]),' pq period 6 from index 1:',all(pq[j]==pq[j+6] for j in range(1,390)))
print('trip1',trip[1])
# ---- convergents ----
q={-1:[],0:[1]}
for j in range(1,300): q[j]=padd(pmul(pq[j-1],q[j-1]),q[j-2])
ell=6
# M = prod_{i=1..6} [[a_i,1],[1,0]]
def mm(X,Y):
    return [[padd(pmul(X[i][0],Y[0][k]),pmul(X[i][1],Y[1][k])) for k in range(2)] for i in range(2)]
M=[[[1],[]],[[],[1]]]
for i in range(2,ell+2): M=mm(M,[[pq[i-1],[1]],[[1],[]]])
tau=padd(M[0][0],M[1][1]); delta=padd(pmul(M[0][0],M[1][1]),psc(pmul(M[0][1],M[1][0]),-1))
print('deg tau',deg(tau),' det',delta)
dl=delta[0]
al=[[],[1]]; be=[[1],[]]
for k in range(1,6):
    al.append(padd(pmul(tau,al[k]),be[k])); be.append(psc(al[k],-dl))
# check
def lift(f): return [((c+1)%3)-1 for c in f]   # coefficients in {-1,0,1}
ah=[lift(x) for x in al]; bh=[lift(x) for x in be]
def imul(f,g):
    if not f or not g: return []
    r_=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        if x:
            for j,y in enumerate(g): r_[i+j]+=x*y
    return r_
def itrim(f):
    f=list(f)
    while f and f[-1]==0: f.pop()
    return f
def iadd(*fs):
    n=max(len(f) for f in fs); return itrim([sum(f[i] if i<len(f) else 0 for f in fs) for i in range(n)])
def isc(f,c): return [c*x for x in f]
# products polys pi_{X,Y,e}
def prodpolys(e):
    A3,A0,B3,B0=ah[3+e],ah[e],bh[3+e],bh[e]
    return {
     ('AA','AA'):imul(A3,A3), ('AA','AB'):isc(imul(A3,A0),2), ('AA','BB'):imul(A0,A0),
     ('AB','AA'):imul(A3,B3), ('AB','AB'):iadd(imul(A3,B0),imul(A0,B3)), ('AB','BB'):imul(A0,B0),
     ('BB','AA'):imul(B3,B3), ('BB','AB'):isc(imul(B3,B0),2), ('BB','BB'):imul(B0,B0)}
PP=[prodpolys(e) for e in range(3)]
Dmax=max(len(v)-1 for pp in PP for v in pp.values())
gaps=[c for c in range(ell) if deg(pq[c])>=2]
print('gap classes',gaps,[deg(pq[c]) for c in gaps])
Qh={c:lift(q[c]) for c in range(0,2*ell+1)}
need=max(len(imul(Qh[c+ell],Qh[c+ell])) for c in gaps)+3
tm=-(r//2)-2; tp=max(Dmax//2+2,need)
W=list(range(tm,tp+1)); idx={t:i for i,t in enumerate(W)}
print('window',tm,tp)
comps=['AA','AB','BB']
def Lval(t):
    return a[t]%MOD if t>=0 else 0
def apply(e,V):
    out={}
    for X in comps:
        for t in W:
            s=0
            for Y in comps:
                pi=PP[e][(X,Y)]
                for n,cn in enumerate(pi):
                    if cn==0: continue
                    for i in range(r+1):
                        if rho[i]%MOD==0: continue
                        if (t+n-i)%3: continue
                        tt=(t+n-i)//3
                        assert tt in idx,(t,n,i,tt)
                        s+=cn*rho[i]*V[(Y,tt)]
            out[(X,t)]=s%MOD
    return out
import numpy as np
NS=len(comps)*len(W)
kidx={(X,t):ci*len(W)+idx[t] for ci,X in enumerate(comps) for t in W}
Mats=[]
for e in range(3):
    Mt=np.zeros((NS,NS),dtype=np.int64)
    for X in comps:
        for t in W:
            for Y in comps:
                pi=PP[e][(X,Y)]
                for n,cn in enumerate(pi):
                    if cn==0: continue
                    for i in range(r+1):
                        if rho[i]%MOD==0 or (t+n-i)%3: continue
                        tt=(t+n-i)//3
                        assert tt in idx
                        Mt[kidx[(X,t)],kidx[(Y,tt)]]+=cn*rho[i]
    Mats.append(Mt%MOD)
def tovec(V): return np.array([V[k] for k in sorted(kidx,key=lambda k:kidx[k])],dtype=np.int64)
def todict(v): return {k:int(v[kidx[k]]) for k in kidx}
V0={(X,t):(Lval(t) if X=='BB' else 0) for X in comps for t in W}
def key(V): return tuple(V[(X,t)] for X in comps for t in W)
def forms(V,c):
    Q1=Qh[c+ell]; Q0=Qh[c]
    P_AA=imul(Q1,Q1); P_AB=isc(imul(Q1,Q0),2); P_BB=imul(Q0,Q0)
    res=[]
    for i in range(3):
        s=0
        for X,Pp in (('AA',P_AA),('AB',P_AB),('BB',P_BB)):
            for n,cn in enumerate(Pp):
                if cn: s+=cn*V[(X,n+i)]
        res.append(s%MOD)
    return res
# validate against direct computation for small k
def Ak_Bk(k):
    if k==0: return [],[1]
    kk,e=divmod(k,3)
    Ak,Bk=Ak_Bk(kk)
    def sub3(f):
        g=[0]*(3*len(f)-2) if f else []
        for i,x in enumerate(f): g[3*i]=x
        return g
    A_=iadd(imul(sub3(Ak),ah[3+e]),imul(sub3(Bk),ah[e])) if (Ak or Bk) else []
    B_=iadd(imul(sub3(Ak),bh[3+e]),imul(sub3(Bk),bh[e]))
    return A_,B_
def Ldirect(F): return sum(c*a[m] for m,c in enumerate(F))%MOD
def Vk_from(k):
    if k==0: return V0
    kk,e=divmod(k,3)
    return apply(e,Vk_from(kk))
ok=True
for k in range(0,25):
    V=Vk_from(k); Ak,Bk=Ak_Bk(k)
    for c in gaps:
        Qq=iadd(imul(Ak,Qh[c+ell]),imul(Bk,Qh[c])) if Ak else Qh[c]
        # reduce check: Qq mod 3 == q_{c+ell k}
        if trim(Qq)!=q[c+ell*k] or len(Qq)!=len(q[c+ell*k]) or Qq[-1]%3==0: ok=False; print('lift mismatch',k)
        direct=[Ldirect(imul([0]*i+[1],imul(Qq,Qq))) for i in range(3)]
        if direct!=forms(V,c): ok=False; print('form mismatch',k,direct,forms(V,c))
print('automaton validated k<25:',ok,flush=True)
# ---- orbit ----
from collections import deque
v0=tovec(V0)
assert all((Mats[e].dot(v0)%MOD==tovec(apply(e,V0))).all() for e in range(3))
seen={v0.tobytes():v0}; dq=deque([v0])
while dq:
    v=dq.popleft()
    for e in range(3):
        u=Mats[e].dot(v)%MOD
        kb=u.tobytes()
        if kb not in seen:
            seen[kb]=u; dq.append(u)
            if len(seen)%2000==0: print('orbit so far',len(seen),flush=True)
    if len(seen)>400000: print('orbit too big'); break
print('orbit size',len(seen),flush=True)
seen={k:todict(v) for k,v in seen.items()}
bad=0
for V in seen.values():
    for c in gaps:
        a0,a1,a2=forms(V,c)
        cond1 = a0%3==0 and a0%9!=0
        det=(a0*a2-a1*a1)
        b=[x//3 for x in (a0,a1,a2)] if all(x%3==0 for x in (a0,a1,a2)) else None
        cond2 = b is not None and (b[0]*b[2]-b[1]*b[1])%3!=0
        if not(cond1 and cond2): bad+=1
print('all orbit states satisfy Lambda!=0 mod 9 and alpha0 alpha2 - alpha1^2 != 0 mod 27:',bad==0)
