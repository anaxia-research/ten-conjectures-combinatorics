import os
# usage: python3 automaton.py e|o|c2 [rho as comma list]
# e, o: even and odd parts of G for Conjecture A3 (default rho 1,8,2,0,-1); c2: (G-1)/x for Conjecture C2 (default rho 1,-2,-1)
# Han-style automaton for the two period-six laws behind conjecture A3.
# Base functional L_G with G(x)=rho(x)G(x^2) exactly; F_e(y)=sum g_{2k}y^k, F_o(y)=sum g_{2k+2}y^k.
# L_{F_sh}(y^m S(y)) = sum_j rho_{2j} L_G(z^{m+sh-j} S(z)).
import sys, numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ps import mahlerG
which=sys.argv[1]            # 'e' or 'o'
rho=[int(x) for x in (sys.argv[2] if len(sys.argv)>2 else ('1,-2,-1' if which=='c2' else '1,8,2,0,-1')).split(',')]
M16=16; M4=4
TL,TH=-4,26; W=TH-TL+1
G=mahlerG(rho,600,2**12)
# the maps and the readouts depend only on rho modulo 16
rho=[r%16 for r in rho]
while rho[-1]==0: rho.pop()
def Gc(m): return G[m] if m>=0 else 0
def pm(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def padd(*ps):
    n=max(len(p) for p in ps); return [sum((p[i] if i<len(p) else 0) for p in ps) for i in range(n)]
def f2(p): 
    p=[x%2 for x in p]
    while len(p)>1 and p[-1]==0: p.pop()
    return p
Z=lambda *e: [1 if i in e else 0 for i in range(max(e)+1)]
if which=='e':
    per=[Z(1),Z(1),Z(1),Z(1,3)]; sh=0; gapn={3:'d3'}
else:   # 'o' (A3, odd part) and 'c2' (conjecture C2): same continued fraction
    per=[Z(2),Z(2,4)]; sh=1; gapn={0:'d2',1:'d4'}
p=len(per)
# denominators q_j over F2 (0/1 integer lifts)
q=[[1]]; qm1=[0]
for j in range(1,2*p+1):
    a=per[(j-1)%p]
    prev2=q[-2] if len(q)>1 else qm1
    q.append(f2(padd(pm(a,q[-1]),prev2)))
# period matrix trace over F2
def mm(X,Y): return [[f2(padd(pm(X[i][0],Y[0][j]),pm(X[i][1],Y[1][j]))) for j in range(2)] for i in range(2)]
Mx=[[[1],[0]],[[0],[1]]]
for a in per: Mx=mm(Mx,[[a,[1]],[[1],[0]]])
tr=f2(padd(Mx[0][0],Mx[1][1]))
Ahat={0:[0],1:[1],2:tr,3:f2(padd(pm(tr,tr),[1]))}; Bhat={0:[1],1:[0],2:[1],3:tr}
D=len(tr)-1
print('period',p,'trace degree',D,'q degrees',[len(x)-1 for x in q])
def idx(block,t):
    assert TL<=t<=TH,(block,t); return block*W+(t-TL)
NQ=3*W; NL=2*W
def transfer_rows(Wpoly,blk,t):
    row={}
    for a,w in enumerate(Wpoly):
        if w==0: continue
        c=t+a
        for i,r in enumerate(rho):
            if (c-i)%2==0:
                k=idx(blk,(c-i)//2); row[k]=row.get(k,0)+w*r
    return row
def build(e):
    TQ=np.zeros((NQ,NQ),dtype=np.int64); TLm=np.zeros((NL,NL),dtype=np.int64)
    Ap,Ae,Bp,Be=Ahat[2+e],Ahat[e],Bhat[2+e],Bhat[e]
    specs={0:[(pm(Ap,Ap),0),(pm([2],pm(Ap,Ae)),1),(pm(Ae,Ae),2)],
           1:[(pm(Ap,Bp),0),(padd(pm(Ap,Be),pm(Ae,Bp)),1),(pm(Ae,Be),2)],
           2:[(pm(Bp,Bp),0),(pm([2],pm(Bp,Be)),1),(pm(Be,Be),2)]}
    for nb,terms in specs.items():
        for t in range(TL,TH+1):
            for Wp,blk in terms:
                for k,v in transfer_rows(Wp,blk,t).items(): TQ[idx(nb,t),k]+=v
    lspecs={0:[(Ap,0),(Ae,1)],1:[(Bp,0),(Be,1)]}
    for nb,terms in lspecs.items():
        for t in range(TL,TH+1):
            for Wp,blk in terms:
                for k,v in transfer_rows(Wp,blk,t).items(): TLm[idx(nb,t),k]+=v
    return TQ%M16, TLm%M4
T0=build(0); T1=build(1)
q0=np.zeros(NQ,dtype=np.int64); l0=np.zeros(NL,dtype=np.int64)
for t in range(TL,TH+1):
    q0[idx(2,t)]=Gc(t)%M16; l0[idx(1,t)]=Gc(t)%M4
# L_F(y^m S(y)) = sum_j rhoe_j L_G(z^{m+sh-j} S(z)):
#   A3: F_e(y)=sum g_{2k}y^k (sh=0), F_o(y)=sum g_{2k+2}y^k (sh=1), rhoe_j=rho_{2j};
#   C2: F=f=(G-1)/x, L_f(z^m S)=L_G(z^{m+1} S): rhoe=[1], sh=1, no halving.
rhoe=[1] if which=='c2' else [rho[2*j] if 2*j<len(rho) else 0 for j in range((len(rho)+1)//2)]
def LF(vec,blk,m,poly,mod):
    # L_F(y^m * poly(y) * S_blk(y)) with S_blk tracked in vec
    tot=0
    for a,c in enumerate(poly):
        if c==0: continue
        for j,r in enumerate(rhoe):
            if r: tot+=c*r*int(vec[idx(blk,m+a+sh-j)])
    return tot%mod
F=[Gc(k+1) for k in range(8)] if which=='c2' else [Gc(2*k+2*sh) for k in range(8)]
Am=[[F[0],F[1]],[F[1],F[2]]]; dA=(Am[0][0]*Am[1][1]-Am[0][1]**2)%M16; idA=pow(dA,-1,M16)
Ai=[[Am[1][1]*idA%M16,-Am[0][1]*idA%M16],[-Am[1][0]*idA%M16,Am[0][0]*idA%M16]]
P=[1,0,1]; P2=pm(P,P)
def Bform(qs,ls,n,u,v):
    # B(y^u Q, y^v Q) mod 8, Q = q_{p+n} A_k + q_n B_k
    X,Y=q[p+n],q[n]
    num=(LF(qs,0,u+v,pm(P2,pm(X,X)),M16)+2*LF(qs,1,u+v,pm(P2,pm(X,Y)),M16)+LF(qs,2,u+v,pm(P2,pm(Y,Y)),M16))%M16
    def c(w):
        return [(LF(ls,0,i+w,pm(P,X),M4)+LF(ls,1,i+w,pm(P,Y),M4))%M4 for i in range(2)]
    cu,cv=c(u),c(v)
    assert all(x%2==0 for x in cu+cv)
    num=(num-sum(cu[a]*Ai[a][b]*cv[b] for a in range(2) for b in range(2)))%M16
    assert num%2==0
    return (num//2)%8
def check(qs,ls):
    out=[]
    for n,kind in gapn.items():
        if kind=='d3': b=Bform(qs,ls,n,0,0)%4; out.append(b==2)
        if kind=='d2': b=Bform(qs,ls,n,0,0)%4; out.append(b==2)
        if kind=='d4':
            b0=Bform(qs,ls,n,0,0); b1=Bform(qs,ls,n,0,1)%4; out.append(b0==4 and b1==2)
    return all(out)
key=lambda a,b: a.astype(np.uint8).tobytes()+b.astype(np.uint8).tobytes()
seen={key(q0,l0)}; frontier=[(q0,l0)]; bad=0; nst=0
while frontier:
    nf=[]
    for qs,ls in frontier:
        nst+=1
        if not check(qs,ls): bad+=1
        for TQ,TLm in (T0,T1):
            nq=(TQ@qs)%M16; nl=(TLm@ls)%M4; kk=key(nq,nl)
            if kk not in seen: seen.add(kk); nf.append((nq,nl))
    frontier=nf
    if len(seen)>2000000: print('too many'); break
print(which,'rho',rho,'orbit size',len(seen),'bad',bad)
