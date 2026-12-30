import os
import sys,pickle
import numpy as np
from collections import deque
p=3; MOD=9
rho=[1,-1,0,0,1,3,2]; r=len(rho)-1
d=pickle.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'k1cf.pkl'),'rb')); pq=d['pq']; a=[x%MOD for x in d['a']]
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
A_=lambda j: pq[j-1]           # a_j, j>=1
# ---- exact periodicity: z^2 zeta_1^2 - rhot = 0 ----
rhot=trim([rho[r-i] for i in range(r+1)])
A=[0,0,1]; B=[]; C=psc(rhot,-1)
trip={1:(A,B,C)}
for j in range(1,20):
    aj=A_(j)
    A2=padd(padd(pmul(A,pmul(aj,aj)),pmul(B,aj)),C); B2=padd(psc(pmul(A,aj),2),B); C2=A
    A,B,C=A2,B2,C2; trip[j+1]=(A,B,C)
def same(t1,t2):
    return any(all(trim(x)==trim(psc(y,s)) for x,y in zip(t1,t2)) for s in (1,2))
t2,t10=trip[2],trip[10]
print('triple(zeta_2) == triple(zeta_10) up to scalar:',same(t2,t10))
print('reduced (|conjugate of zeta_2|<1): degC-degA-deg a_2 =',deg(t2[2])-deg(t2[0])-deg(A_(2)))
print('a_{i+8}=a_i for 2<=i<=290 (data):',all(trim(pq[j])==trim(pq[j+8]) for j in range(1,290)))
# ---- convergents ----
q={-1:[],0:[1]}; P={-1:[1],0:[]}
for j in range(1,290):
    q[j]=padd(pmul(A_(j),q[j-1]),q[j-2]); P[j]=padd(pmul(A_(j),P[j-1]),P[j-2])
s=[deg(q[j]) for j in range(0,30)]
print('s_j',s)
print('p_8(0), p_16(0) =',(P[8][0] if P[8] else 0),(P[16][0] if P[16] else 0))
ell=8; j0=1; c=8
def mm(X,Y): return [[padd(pmul(X[i][0],Y[0][k]),pmul(X[i][1],Y[1][k])) for k in range(2)] for i in range(2)]
M=[[[1],[]],[[],[1]]]
for i in range(j0+1,j0+ell+1): M=mm(M,[[A_(i),[1]],[[1],[]]])
tau=padd(M[0][0],M[1][1]); delta=padd(pmul(M[0][0],M[1][1]),psc(pmul(M[0][1],M[1][0]),-1))
print('deg tau',deg(tau),'det',delta)
dl=delta[0]
al=[[],[1]]; be=[[1],[]]
for k in range(1,60):
    al.append(padd(pmul(tau,al[k]),be[k])); be.append(psc(al[k],-dl))
# check q_{c+ell k} = al_k q_{c+ell} + be_k q_c
print('q_{8+8k}=al_k q_16+be_k q_8 (k<8):',all(q[c+ell*k]==padd(pmul(al[k],q[c+ell]),pmul(be[k],q[c])) for k in range(8)))
pickle.dump(dict(q=q,P=P,al=al,be=be,tau=tau),open('k1conv.pkl','wb'))
def lift(f): return [((x+1)%3)-1 for x in f]
ah=[lift(x) for x in al[:6]]; bh=[lift(x) for x in be[:6]]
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
    fs=[f for f in fs if f]
    if not fs: return []
    n=max(len(f) for f in fs); return itrim([sum(f[i] if i<len(f) else 0 for f in fs) for i in range(n)])
def isc(f,c): return [c*x for x in f]
def prodpolys(e):
    A3,A0,B3,B0=ah[3+e],ah[e],bh[3+e],bh[e]
    return {('AA','AA'):imul(A3,A3),('AA','AB'):isc(imul(A3,A0),2),('AA','BB'):imul(A0,A0),
            ('AB','AA'):imul(A3,B3),('AB','AB'):iadd(imul(A3,B0),imul(A0,B3)),('AB','BB'):imul(A0,B0),
            ('BB','AA'):imul(B3,B3),('BB','AB'):isc(imul(B3,B0),2),('BB','BB'):imul(B0,B0)}
PP=[prodpolys(e) for e in range(3)]
Dmax=max(len(v)-1 for pp in PP for v in pp.values() if v)
Q1=lift(q[c+ell]); Q0=lift(q[c])
P_AA=imul(Q1,Q1); P_AB=isc(imul(Q1,Q0),2); P_BB=imul(Q0,Q0)
tm=-(r//2)-2; tp=max(Dmax//2+2,len(P_AA))
W=list(range(tm,tp+1)); idx={t:i for i,t in enumerate(W)}
print('Dmax',Dmax,'window',tm,tp)
comps=['AA','AB','BB']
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
                        assert tt in idx,(t,n,i,tt)
                        Mt[kidx[(X,t)],kidx[(Y,tt)]]+=cn*rho[i]
    Mats.append(Mt%MOD)
def Lval(t): return a[t] if t>=0 else 0
v0=np.zeros(NS,dtype=np.int64)
for t in W: v0[kidx[('BB',t)]]=Lval(t)
def formvec(shift):
    w=np.zeros(NS,dtype=np.int64)
    for X,Pp in (('AA',P_AA),('AB',P_AB),('BB',P_BB)):
        for n,cn in enumerate(Pp):
            if cn: w[kidx[(X,n+shift)]]+=cn
    return w%MOD
phi=formvec(-1); psi=formvec(-2)
# validation against direct computation
def sub3(f):
    if not f: return []
    g=[0]*(3*len(f)-2)
    for i,x in enumerate(f): g[3*i]=x
    return g
memo={0:([],[1])}
def AB(k):
    if k in memo: return memo[k]
    kk,e=divmod(k,3); Ak,Bk=AB(kk)
    memo[k]=(iadd(imul(sub3(Ak),ah[3+e]),imul(sub3(Bk),ah[e])),iadd(imul(sub3(Ak),bh[3+e]),imul(sub3(Bk),bh[e])))
    return memo[k]
def Vk(k):
    if k==0: return v0
    kk,e=divmod(k,3); return Mats[e].dot(Vk(kk))%MOD
def LG(F,t): return sum(cf*Lval(m+t) for m,cf in enumerate(F))%MOD
ok=True
for k in range(0,30):
    Ak,Bk=AB(k)
    Qq=iadd(imul(Ak,Q1),imul(Bk,Q0))
    tgt=q[c+ell*k]
    if trim(Qq)!=tgt or len(Qq)!=len(tgt) or Qq[-1]%3==0: ok=False; print('lift mismatch',k)
    Q2=imul(Qq,Qq)
    dphi,dpsi=LG(Q2,-1),LG(Q2,-2)
    V=Vk(k)
    if (dphi,dpsi)!=(int(phi.dot(V)%MOD),int(psi.dot(V)%MOD)): ok=False; print('form mismatch',k)
print('automaton validated k<30:',ok,flush=True)
print('phi,psi on k=0..26:',[(int(phi.dot(Vk(k))%9),int(psi.dot(Vk(k))%9)) for k in range(27)])
pickle.dump(dict(Mats=Mats,v0=v0,phi=phi,psi=psi,W=W),open('k1mats.pkl','wb'))
# orbit
seen={v0.tobytes()}; dq=deque([v0]); bad=[]
nst=0
while dq:
    v=dq.popleft(); nst+=1
    ps=int(psi.dot(v)%MOD)
    if ps%3!=0 or ps==0: bad.append(('psi',ps))
    for e in range(3):
        u=Mats[e].dot(v)%MOD
        if e in (0,1):
            ph=int(phi.dot(u)%MOD)
            if ph%3!=0 or ph==0: bad.append(('phi',e,ph))
        kb=u.tobytes()
        if kb not in seen:
            seen.add(kb); dq.append(u)
            if len(seen)%20000==0: print('orbit so far',len(seen),flush=True)
    if len(seen)>3000000: print('orbit too big'); break
print('orbit size',len(seen),'bad',len(bad),bad[:5],flush=True)
