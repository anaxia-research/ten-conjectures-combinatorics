import sympy as sp
x,y,z=sp.symbols('x y z')
def check(a,b):
    d=a*b
    g=x*z**(a-1)-y**a
    f=sp.expand(y*z**(d-1)-g**b)
    fx,fy,fz=[sp.diff(f,v) for v in (x,y,z)]
    rho=[(a-1)*x*z**(a-1)+a*(d-1)*y**a,(d-1)*y*z**(a-1),-z**a]
    D1=[z**(d-1)+a*b*g**(b-1)*y**(a-1), b*g**(b-1)*z**(a-1), 0]
    G=-y**a
    lam=sp.Rational(b,d-1)
    nu=(a*b*(b-1)+lam*(a-1))/(a*(d-1))
    h=lam*y**(a-1)*G**(b-2)+nu*y**(a-1)*G**(b-3)*x*z**(a-1)
    num=[sp.expand(D1[i]+h*rho[i]) for i in range(3)]
    q=[sp.cancel(t/z**a) for t in num]
    ok_poly=all(sp.Poly(sp.together(t).as_numer_denom()[1],x,y,z).total_degree()==0 for t in q)
    syz=sp.expand(sum(q[i]*[fx,fy,fz][i] for i in range(3)))
    det=sp.expand(sp.Matrix([[x,y,z],rho,q]).det())
    return ok_poly, syz==0, sp.simplify(det/f)
for a,b in [(2,3),(2,4),(3,3),(2,5),(3,4),(4,3),(3,5),(5,3),(4,4)]:
    print(a,b,check(a,b))
