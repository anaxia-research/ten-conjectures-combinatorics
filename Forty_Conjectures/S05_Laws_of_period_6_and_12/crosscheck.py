import os
# Cross-check the automaton readout against a direct computation of B(Q,Q) for explicit lifts Q_j.
import sys, pickle
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'automaton.py')).read().split('key=lambda')[0]
which=sys.argv[1]; sys.argv=[sys.argv[0],which]+sys.argv[2:]
exec(src)
from ps import mahlerG
mod=2**16
Gb=mahlerG(rho,3000,mod)
Fd=[Gb[k+1] for k in range(2900)] if which=='c2' else [Gb[2*k+2*sh] for k in range(1400)]
def pmm(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%mod
    return r
def Lf(g): return sum(c*Fd[m] for m,c in enumerate(g))%mod
A=[[Fd[0],Fd[1]],[Fd[1],Fd[2]]]; d=(A[0][0]*A[1][1]-A[0][1]**2)%mod; idt=pow(d,-1,mod)
Aim=[[A[1][1]*idt%mod,-A[0][1]*idt%mod],[-A[1][0]*idt%mod,A[0][0]*idt%mod]]
def cvec(g):
    pg=pmm(P,g); return [Lf([0]*i+pg) for i in range(2)]
def Bf(g,h):
    num=(Lf(pmm(P2,pmm(g,h)))-sum(cvec(g)[a]*Aim[a][b]*cvec(h)[b] for a in range(2) for b in range(2)))%mod
    return num//2
# explicit lifts A_k,B_k by the recursion, k up to 40
def sub2(a):
    r=[0]*(2*len(a)-1)
    for i,x in enumerate(a): r[2*i]=x
    return r
AK={0:[0],1:[1]}; BK={0:[1],1:[0]}
for k in range(1,40):
    for e in (0,1):
        AK[2*k+e]=padd(pm(sub2(AK[k]),Ahat[2+e]),pm(sub2(BK[k]),Ahat[e]))
        BK[2*k+e]=padd(pm(sub2(AK[k]),Bhat[2+e]),pm(sub2(BK[k]),Bhat[e]))
# automaton states along k
states={0:(q0,l0)}
for k in range(1,40):
    for e in (0,1):
        TQ,TLm=(T0,T1)[e]; qs,ls=states[k] if k in states else (None,None)
for k in range(0,40):
    pass
def state(k):
    if k==0: return q0,l0
    bits=bin(k)[2:]; qs,ls=q0,l0
    for b in bits:
        TQ,TLm=(T0,T1)[int(b)]; qs=(TQ@qs)%M16; ls=(TLm@ls)%M4
    return qs,ls
ok=True
for k in range(0,40):
    qs,ls=state(k)
    for n in gapn:
        Q=padd(pm(q[p+n],AK[k]),pm(q[n],BK[k]))
        while len(Q)>1 and Q[-1]==0: Q.pop()
        s=len(Q)-1
        if 2*s+12>len(Fd)-10: continue
        d0=Bf(Q,Q)%8; d1=Bf(Q,[0]+Q)%8
        a0=Bform(qs,ls,n,0,0); a1=Bform(qs,ls,n,0,1)
        if d0!=a0 or (gapn[n]=='d4' and d1%4!=a1%4): ok=False; print('MISMATCH',k,n,d0,a0,d1,a1)
        if k<6: print(which,'k',k,'n',n,'deg',s,'B(Q,Q) mod 8',d0,'B(Q,yQ) mod 8',d1)
print(which,'cross-check ok',ok)
