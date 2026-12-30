import pickle
d=pickle.load(open('k1conv.pkl','rb')); q=d['q']; al=d['al']; be=d['be']
p=3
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
def sub3(f):
    if not f: return []
    g=[0]*(3*len(f)-2)
    for i,x in enumerate(f): g[3*i]=x
    return g
def monic(f): iv=pow(f[-1],-1,3); return [(x*iv)%3 for x in f]
def co(f,i): return f[i] if 0<=i<len(f) else 0
def corners(A,C):
    S=len(A)-1; assert len(C)-1==S-1
    T=(co(C,S-3)+co(A,S-1)*co(C,S-2)-co(A,S-2)+co(C,S-2)+1)%3
    Mv=(co(C,0)+co(A,S-1)*co(C,1)-co(A,1)-co(C,1))%3
    L=(co(A,3)*co(C,0)-co(A,0)*co(C,3)+co(A,2)*co(C,1)-co(A,1)*co(C,2))%3
    return T,Mv,L
# direct: S=27m', J with s_J=S: J=8+8k, k=3m'-1
for mp in range(1,11):
    k=3*mp-1; J=8+8*k
    A=monic(q[J]); C=monic(q[J-1])
    assert len(A)-1==27*mp
    print('m\'=',mp,'corners (T,M,L)=',corners(A,C))
# structural identity for k'>=1
ok=True
for kp in range(1,8):
    k=3*kp+2
    A1=padd(pmul(sub3(al[kp]),q[48]),pmul(sub3(be[kp]),q[24])); C1=padd(pmul(sub3(al[kp]),q[47]),pmul(sub3(be[kp]),q[23]))
    if A1!=q[8+8*k] or C1!=q[7+8*k]: ok=False
print('q_{8+8k}=al_k\'(z^3)q48+be_k\'(z^3)q24 and q_{7+8k}=al_k\'(z^3)q47+be_k\'(z^3)q23 (k=3k\'+2, k\'<8):',ok)
# finite-state check
# T for k'>=1: uses top coefficients of monic q48,q47
A=monic(q[48]); C=monic(q[47])
print('deg q48,q47,q24,q23:',len(q[48])-1,len(q[47])-1,len(q[24])-1,len(q[23])-1)
S=len(A)-1
Tk=(co(C,S-3)+co(A,S-1)*co(C,S-2)-co(A,S-2)+co(C,S-2)+1)%3
print('T (k\'>=1, from q48,q47 tops):',Tk)
# reachable (a0,b0)
def low(f,n): return [co(f,i) for i in range(n)]
st={(0,1)}; frontier=[(0,1)]
while frontier:
    a0,b0=frontier.pop()
    for e in range(3):
        n0=((a0*co(al[3+e],0)+b0*co(al[e],0))%3,(a0*co(be[3+e],0)+b0*co(be[e],0))%3)
        if n0 not in st: st.add(n0); frontier.append(n0)
print('reachable (alpha_k(0),beta_k(0)):',sorted(st))
# states (a0,a1,b0,b1) at k'=3k''+e >=1
quads=set()
for (a0,b0) in st:
    for e in range(3):
        A0=(a0*co(al[3+e],0)+b0*co(al[e],0))%3; A1_=(a0*co(al[3+e],1)+b0*co(al[e],1))%3
        B0=(a0*co(be[3+e],0)+b0*co(be[e],0))%3; B1=(a0*co(be[3+e],1)+b0*co(be[e],1))%3
        quads.add(((a0,b0,e),(A0,A1_,B0,B1)))
bad=[]
q48,q24,q47,q23=q[48],q[24],q[47],q[23]
lA=q48[-1]; lC=q47[-1]
for (src,(a0,a1,b0,b1)) in quads:
    if src==((0,1,0)): continue   # this is k''=0,e=0 i.e. k'=0, excluded (handled directly)
    # alpha(z^3) mod z^4 = a0 + a1 z^3, beta(z^3) mod z^4 = b0 + b1 z^3; overall factor 1/lead(alpha)
    Al=padd(pmul([a0,0,0,a1],low(q48,4)),pmul([b0,0,0,b1],low(q24,4)))
    Cl=padd(pmul([a0,0,0,a1],low(q47,4)),pmul([b0,0,0,b1],low(q23,4)))
    Al=[ (co(Al,i)*pow(lA,-1,3))%3 for i in range(4)]; Cl=[(co(Cl,i)*pow(lC,-1,3))%3 for i in range(4)]
    Mv=(Cl[0]+co(A,S-1)*Cl[1]-Al[1]-Cl[1])%3
    L=(Al[3]*Cl[0]-Al[0]*Cl[3]+Al[2]*Cl[1]-Al[1]*Cl[2])%3
    if Mv or L: bad.append((src,(a0,a1,b0,b1),Mv,L))
print('states checked',len(quads),'bad',bad)
