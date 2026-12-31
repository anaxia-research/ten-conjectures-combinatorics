from fractions import Fraction as Fr
import sympy as sp
class Field:
    def __init__(self,d):
        X=sp.symbols('X'); self.d=d
        self.phi=[int(c) for c in sp.Poly(sp.cyclotomic_poly(d,X),X).all_coeffs()][::-1]  # low->high, monic
        self.n=len(self.phi)-1
    def red(self,a):
        a=list(a); n=self.n
        for i in range(len(a)-1,n-1,-1):
            c=a[i]
            if c:
                for j in range(n+1): a[i-n+j]-=c*self.phi[j]
        a=a[:n]+[Fr(0)]*(n-len(a[:n])); return tuple(a)
    def mul(self,a,b):
        r=[Fr(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y: r[i+j]+=x*y
        return self.red(r)
    def add(self,a,b): return tuple(x+y for x,y in zip(a,b))
    def neg(self,a): return tuple(-x for x in a)
    def sc(self,c,a): return tuple(Fr(c)*x for x in a)
    def zero(self): return tuple([Fr(0)]*self.n)
    def one(self): return self.red([Fr(1)])
    def zeta(self): return self.red([Fr(0),Fr(1)])
    def pw(self,a,e):
        r=self.one(); b=a
        while e:
            if e&1: r=self.mul(r,b)
            b=self.mul(b,b); e>>=1
        return r
    def iszero(self,a): return all(x==0 for x in a)
