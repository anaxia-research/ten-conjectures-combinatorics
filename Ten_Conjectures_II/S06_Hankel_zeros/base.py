import sympy as sp
t,x,z,q=sp.symbols('t x z zeta')
def s(m,w):
    r=0;i=0
    while m: r+=w[i]*(m&1); m>>=1; i+=1
    return r
def h(n,w): return sp.Matrix(n,n,lambda i,j:s(i+j,w)).det()
def gt(n,w):
    d=lambda m: s(m+1,w)-s(m,w)
    return sp.Matrix(n,n,lambda i,j: d(i+j) if j<n-1 else 1).det()
w=[1,t,x]
for n in (3,4):
    H=sp.factor(sp.expand(h(n,w))); G=sp.factor(sp.expand(gt(n,w)))
    print(n,'h =',H,'   gtilde =',G)
    # at t=2 zeta, x=4 zeta^(j+2) = 4 zeta z  (z = zeta^(j+1))
    Hs=sp.factor(sp.expand(H.subs({t:2*q,x:4*q*z}))); Gs=sp.factor(sp.expand(G.subs({t:2*q,x:4*q*z})))
    print('   at t=2zeta, x=4 zeta^(j+2):  h =',Hs,'   gtilde =',Gs)
