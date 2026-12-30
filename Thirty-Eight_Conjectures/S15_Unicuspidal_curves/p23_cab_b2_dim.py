import sympy as sp, sys
x,y,z=sp.symbols('x y z')
def monos(k): return [x**i*y**j*z**(k-i-j) for i in range(k+1) for j in range(k+1-i)]
for a in range(2,7):
    d=2*a; g=x*z**(a-1)-y**a
    f=sp.expand(y*z**(d-1)-g**2)
    fx,fy,fz=[sp.diff(f,v) for v in (x,y,z)]
    k=a; M=monos(k); n=len(M)
    cs=sp.symbols('c0:%d'%(3*n))
    A=sum(cs[i]*M[i] for i in range(n)); B=sum(cs[n+i]*M[i] for i in range(n)); C=sum(cs[2*n+i]*M[i] for i in range(n))
    eqs=sp.Poly(sp.expand(A*fx+B*fy+C*fz),x,y,z).coeffs()
    sol=sp.linsolve(eqs,cs); s=list(sol)[0]
    free=sorted(set().union(*[e.free_symbols for e in s]),key=str)
    print('a',a,'dim AR_a',len(free))
    for p in free:
        sub={q:(1 if q==p else 0) for q in free}
        V=[sp.factor(sp.expand(t.subs(dict(zip(cs,s))).subs(sub))) for t in (A,B,C)]
        print('   ',V)
