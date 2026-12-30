import os, sys, pickle; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from sympy import symbols, expand, Poly, cancel, together, fraction, factor
z,w,x=symbols('z w x')
A1,A2,A3,A4=z+1,z**4+z**3,z+1,z**2+z
zeta=A1+1/(A2+1/(A3+1/(A4+w)))
eq=cancel(together(zeta*w-1))
n,dn=fraction(eq)
print('quadratic for omega in z:',factor(n))
# convert: omega(z) = z^{-1} Gamma(1/z): substitute z=1/x, w = x*G
G=symbols('G')
e2=cancel(together(n.subs(w,x*G).subs(z,1/x)))
nn,dd=fraction(e2)
print('in x:',factor(nn))
d=pickle.load(open(os.path.join(HERE,'e1g.pkl'),'rb'))
Gam=d['Gam']; MOD=64; L=200
p=Poly(expand(nn),G)
# evaluate polynomial in G with coefficients in Z[x] on the series
def mul(a,b):
    r=[0]*L
    for i in range(L):
        if a[i]:
            for j in range(L-i): r[i+j]=(r[i+j]+a[i]*b[j])%MOD
    return r
g=[c%MOD for c in Gam[:L]]
g2=mul(g,g)
res=[0]*L
for (k,),coef in p.terms():
    cp=Poly(coef,x).all_coeffs()[::-1]
    cs=[0]*L
    for i,cc in enumerate(cp): cs[i]=int(cc)%MOD
    term=cs if k==0 else (mul(cs,g) if k==1 else mul(cs,g2))
    res=[(a+b)%MOD for a,b in zip(res,term)]
print('quadratic satisfied mod 64 to order',L,':',all(v==0 for v in res))
