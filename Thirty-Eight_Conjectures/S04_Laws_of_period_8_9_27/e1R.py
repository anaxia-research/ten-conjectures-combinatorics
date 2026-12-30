from sympy import *
x,G=symbols('x G')
p=1+2*x+x**2+2*x**5
a=x**3*p; b=(1+x)*p; c=-(1+x+x**2)*(1+x-x**2+x**3)
N=3-4*x-2*x**2+x**3+2*x**4
rho=1-x+4*x**2-2*x**4-2*x**5
# reduce polynomial in G modulo a G^2 + b G + c
def red(e):
    e=expand(e)
    P=Poly(e,G)
    # G^2 = -(bG+c)/a
    r0=0; r1=0
    # iterative reduction
    coeffs=P.all_coeffs()[::-1]
    # represent as list of coeffs c_k for G^k
    while len(coeffs)>2:
        k=len(coeffs)-1; ck=coeffs.pop()
        # ck G^k = ck G^{k-2} G^2 = ck G^{k-2} * (-(b G + c)/a)
        coeffs[k-1]=coeffs[k-1]+ck*(-b/a)
        coeffs[k-2]=coeffs[k-2]+ck*(-c/a)
    while len(coeffs)<2: coeffs.append(0)
    return [cancel(together(cc)) for cc in coeffs]
# q(z)=a(x^2) z^2 + b(x^2) z + c(x^2) at z=G^2
a2=a.subs(x,x**2); b2=b.subs(x,x**2); c2=c.subs(x,x**2)
qG2=red(a2*G**4+b2*G**2+c2)
print('q(G^2) = A + B G with A,B=')
for cc in qG2: print('  ',factor(cc))
