import os; HERE=os.path.dirname(os.path.abspath(__file__))
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f2x import *
from sympy import symbols, Poly, factor, cancel, fraction, expand, together
x=symbols('x')
def tofrac(expr):
    expr=cancel(together(expr))
    n,d=fraction(expr)
    def red(p):
        P_=Poly(expand(p),x)
        cs=P_.all_coeffs()[::-1]
        # 2-adic: remove common power of 2? assume integral
        return frombits([int(c)%2 for c in cs])
    return F(red(n),red(d))
p=1+2*x+x**2+2*x**5
c=-(1+x+x**2)*(1+x-x**2+x**3)
N=3-4*x-2*x**2+x**3+2*x**4
rho=1-x+4*x**2-2*x**4-2*x**5
t0=cancel((N*p-c)/(2*p))
r0_part=tofrac(t0)
g_part=tofrac(cancel((1+x+rho)/2))
A2=-(x**2 + x + 1)*(x**21 - 5*x**20 - 2*x**19 - x**18 - 6*x**17 - 17*x**16 - 6*x**15 - 7*x**14 - 10*x**13 - 18*x**12 - 10*x**11 - 11*x**10 - 11*x**9 - 17*x**8 - 17*x**7 - 19*x**6 - 18*x**5 - 16*x**4 - 13*x**3 - 8*x**2 - 4*x - 1)/(x**3*(2*x**5 + x**2 + 2*x + 1)**2)
B2=-(x + 1)**2*(x**2 + x + 1)*(x**5 + x**3 + x + 1)*(2*x**10 + x**4 + 2*x**2 + 1)/(x**3*(2*x**5 + x**2 + 2*x + 1))
b2bar=tofrac(((1+x)*p).subs(x,x**2))
beta0=tofrac(A2)/b2bar; beta1=tofrac(B2)/b2bar
x3=F(P(3))
R0=r0_part + x3*beta0
R1=g_part + x3*beta1
print('beta = ',beta0,'+',beta1,'G')
print('R0 =',R0); print('R1 =',R1)
print('R0 num',factor_str(R0.n),' den',factor_str(R0.d))
print('R1 num',factor_str(R1.n),' den',factor_str(R1.d))
import pickle
pickle.dump((R0.n,R0.d,R1.n,R1.d),open(os.path.join(HERE,'e1R.pkl'),'wb'))
