import os, sys, pickle; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from Lf import *
c0n,c0d,_,_=pickle.load(open(os.path.join(HERE,'e1c.pkl'),'rb'))
c=F(c0n,c0d)
ce,co=ratparity(c)
cee,ceo=ratparity(ce); coe,coo=ratparity(co)
w1=coe; w3=coo; w2=co+ceo
# w0 = w + ce + cee
print('c =',c); print('w1 =',w1); print('w2 =',w2); print('w3 =',w3)
# A: f = X*(w1+w2)
fA=F(P(1))*(w1+w2)
k=ce+cee+coe+co+ceo+coo
print('fA =',fA,' poles at 0?', fA.d&1==0)
print('k =',k)
# arithmetic in F2(y)[X]/(W), W=(1+y)^2X^2+yX+y  => X^2 = mu*(X+1), mu=y/(1+y)^2 ; elements (a,b)=a+bX, a,b in F2(y) (use F with variable y)
mu=F(P(1),P(2,0))
def emul(u,v):
    a,b=u; c_,d=v
    bd=b*d
    return (a*c_+bd*mu, a*d+b*c_+bd*mu)
def eadd(u,v): return (u[0]+v[0],u[1]+v[1])
def epoly(n):  # polynomial in X (int bitmask) evaluated
    r=(F(0),F(0)); xp=(F(1),F(0))
    for i in range(deg(n)+1):
        if (n>>i)&1: r=eadd(r,xp)
        xp=emul(xp,(F(0),F(1)))
    return r
def einv(u):
    a,b=u
    # conj: X -> X+mu ; a+bX -> (a+b mu) + bX
    cj=(a+b*mu,b)
    nm=emul(u,cj)
    assert nm[1].iszero()
    return (cj[0]/nm[0],cj[1]/nm[0])
def evalrat(r):
    return emul(epoly(r.n),einv(epoly(r.d)))
def trace(r):
    a,b=evalrat(r)
    return b*mu   # Tr(a+bX)=2a+b(X1+X2)= b*mu
TA=trace(fA)
A=F(P(1,0))*TA/F(P(1))
print('A(y) =',A,'  target 1/(1+y):',A==F(1,P(1,0)))
Tc=trace(c); Tk=trace(k)
print('Tr c =',Tc); print('Tr k =',Tk)
# need Tr(c) = mu + Tk^2 + Tk
print('B check (Tr c == mu + Tk^2 + Tk):', Tc==mu+Tk*Tk+Tk)
