# Checks for the type D families (arXiv 2606.26776, conj:D families): cable decompositions and local identities.
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gard import *
def ctx(n):
    m=n+1
    tm=lambda i: (n+1-i) if i<=n-1 else (1 if i==n else 0)   # paper T_n plain swap, T_{n+1} twisted
    G=lambda i: gen(m,tm(i))
    Dl=lambda J: longest(m,sorted(tm(i) for i in J))
    NF=lambda fs: normalize(m,fs)
    return m,G,Dl,NF
def sets(n,k):
    if n%2==1:
        J1={i for i in range(1,n+1) if i%4!=0}; J2={i for i in range(k,n) if i%4!=2}|{n+1}; N=n+1
    else:
        s=(-1)**(n//2)
        J1={i for i in range(1,n-2+s+1) if i%4!=0}|{n+1}; J2={i for i in range(k,n-2-s+1) if i%4!=2}|{n}; N=2*n
    return J1,J2,N
def case_a(n,k):
    m,G,Dl,NF=ctx(n); J1,J2,N=sets(n,k); M=(n+1)//2
    X=[Dl(J1)]; Y=[Dl(J2)]
    lf = n if n%4==3 else n+1          # leaf used for iota_M
    of = n+1 if lf==n else n
    iot=[None]+[G(2*i-1) for i in range(1,M)]+[G(lf)]
    def cab(i):
        if i<M-1: return [G(2*i),G(2*i-1),G(2*i+1),G(2*i)]
        return [G(n-1),G(n-2),G(lf),G(n-1)]
    t=[G(n),G(n+1)]
    odd=[i for i in range(1,M) if i%2==1]; even=[i for i in range(1,M) if i%2==0]
    a=[f for i in odd for f in cab(i)]; b=[f for i in even for f in cab(i)]
    if (M-1)%2==1: b+=t
    else: a+=t
    # X = F_X a, Y = F_Y b with F in iota-group; check by multiplying negative iotas to the other side
    E=[iot[i] for i in range(1,M+1)]
    if n%4==3:
        okX = NF(X)==NF(E+a)
        FY=[iot[i] for i in range(2,M)]+([iot[1]] if k==1 else [])
        okY = NF([iot[M]]+Y)==NF(FY+b)      # Y = iota_M^{-1} FY b
    else:
        okX = NF([iot[M]]+X)==NF([iot[i] for i in range(1,M)]+a)   # X = iota_M^{-1} iota_1..iota_{M-1} a
        FY=[iot[i] for i in range(2,M+1)]+([iot[1]] if k==1 else [])
        okY = NF(Y)==NF(FY+b)
    D=longest(m,range(m))
    okD = NF((a+b)*M)==[D]
    q=2*M-3+(1 if k==1 else 0)
    okP = NF((X+Y)*M)==NF([D]+E*q)
    return okX,okY,okD,okP
def case_b(n,k):
    m,G,Dl,NF=ctx(n); J1,J2,N=sets(n,k); M=n//2
    X=[Dl(J1)]; Y=[Dl(J2)]
    lf = n+1 if n%4==0 else n
    iot=[None]+[G(2*i-1) for i in range(1,M)]+[G(lf)]
    blk=Dl({n-3,n-2,n-1,lf}); R=comp(inv(comp(G(n-3),G(lf))),blk)
    def th(i):
        if i<M-1: return [G(2*i),G(2*i-1),G(2*i+1),G(2*i)]
        return [R]
    t=[G(n),G(n+1)]
    odd=[i for i in range(1,M) if i%2==1]; even=[i for i in range(1,M) if i%2==0]
    A=[f for i in odd for f in th(i)]; B=[f for i in even for f in th(i)]
    if (M-1)%2==1: B+=t
    else: A+=t
    E=[iot[i] for i in range(1,M+1)]
    if n%4==0:
        okX = NF(X)==NF(E+A)
        FY=[iot[i] for i in range(2,M)]+([iot[1]] if k==1 else [])
        okY = NF([iot[M]]+Y)==NF(FY+B)
    else:
        okX = NF([iot[M]]+X)==NF([iot[i] for i in range(1,M)]+A)
        FY=[iot[i] for i in range(2,M+1)]+([iot[1]] if k==1 else [])
        okY = NF(Y)==NF(FY+B)
    D=longest(m,range(m))
    okC = NF((A+B)*n)==[D,D]
    q=2*(2*M-3+(1 if k==1 else 0))
    okP = NF((X+Y)*n)==NF([D,D]+E*q)
    return okX,okY,okC,okP
if __name__=='__main__':
    for n in range(3,16,2):
        for k in (3,1): print('a',n,k,case_a(n,k),flush=True)
    for n in range(4,17,2):
        for k in (3,1): print('b',n,k,case_b(n,k),flush=True)
