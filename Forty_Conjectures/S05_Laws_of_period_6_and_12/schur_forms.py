import os
# Even/odd split: F_e(y)=sum g_{2k} y^k, F_o(y)=sum g_{2k+2} y^k. Schur with P=1+y^2.
import sys, pickle
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ps import mahlerG, vpdet
K=20; mod=2**K
rho=[int(x) for x in (sys.argv[1] if len(sys.argv)>1 else '1,8,2,0,-1').split(',')]
n0=int(sys.argv[2]) if len(sys.argv)>2 else 60
G=mahlerG(rho,4*n0+200,mod)
def pm(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%mod
    return r
P=[1,0,1]; P2=pm(P,P)
res={}
for name,sh in (('e',0),('o',1)):
    F=[G[2*k+2*sh] for k in range(2*n0+40)]
    def Lf(g): return sum(c*F[m] for m,c in enumerate(g))%mod
    A=[[F[0],F[1]],[F[1],F[2]]]; d=(A[0][0]*A[1][1]-A[0][1]**2)%mod; idt=pow(d,-1,mod)
    Ai=[[A[1][1]*idt%mod,-A[0][1]*idt%mod],[-A[1][0]*idt%mod,A[0][0]*idt%mod]]
    def cvec(g):
        pg=pm(P,g); return [Lf([0]*i+pg) for i in range(2)]
    def Bf(g,h):
        num=Lf(pm(P2,pm(g,h))); cg,ch=cvec(g),cvec(h)
        num-=sum(cg[a]*Ai[a][b]*ch[b] for a in range(2) for b in range(2)); num%=mod
        assert num%2==0; return num//2
    Bm=[[Bf([0]*a+[1],[0]*b+[1]) for b in range(n0)] for a in range(n0)]
    vals=[vpdet([r[:n] for r in Bm[:n]],2,K-4) for n in range(1,n0+1)]
    T=[Lf(pm(P2,[0]*m+[1]))//2%2 for m in range(2*n0)]
    print(name,'nu det B_k (k=1..):',vals[:24])
    print(name,'Tbar:',''.join(map(str,T[:72])))
    print(name,'Bbar Hankel:',all(Bm[a][b]%2==T[a+b] for a in range(n0) for b in range(n0)))
    res[name]=(T,Bm,F)
pickle.dump(res,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'split.pkl'),'wb'))
