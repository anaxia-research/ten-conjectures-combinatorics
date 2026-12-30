# F2[x] as python ints; F2(x) as reduced fractions (n,d)
def deg(a): return a.bit_length()-1
def mul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1; b>>=1
    return r
def divmod2(a,b):
    q=0; db=deg(b)
    while a and deg(a)>=db:
        s=deg(a)-db; q^=1<<s; a^=b<<s
    return q,a
def gcd(a,b):
    while b: a,b=b,divmod2(a,b)[1]
    return a
def P(*exps):
    r=0
    for e in exps: r^=1<<e
    return r
def frombits(coeffs):  # list of ints mod 2
    r=0
    for i,c in enumerate(coeffs):
        if c%2: r|=1<<i
    return r
class F:
    def __init__(s,n,d=1):
        if d==0: raise ZeroDivisionError
        g=gcd(n,d) if n else d
        s.n=divmod2(n,g)[0]; s.d=divmod2(d,g)[0]
    def __add__(s,o):
        o=o if isinstance(o,F) else F(o)
        return F(mul(s.n,o.d)^mul(o.n,s.d),mul(s.d,o.d))
    __radd__=__add__; __sub__=__add__
    def __mul__(s,o):
        o=o if isinstance(o,F) else F(o)
        return F(mul(s.n,o.n),mul(s.d,o.d))
    __rmul__=__mul__
    def inv(s): return F(s.d,s.n)
    def __truediv__(s,o):
        o=o if isinstance(o,F) else F(o)
        return s*o.inv()
    def __eq__(s,o):
        o=o if isinstance(o,F) else F(o)
        return mul(s.n,o.d)==mul(o.n,s.d)
    def iszero(s): return s.n==0
    def series(s,L,shift=0):
        # Laurent: returns (v, coeffs) with s = x^v * series; we require d not divisible by x after shifting
        n,d=s.n,s.d; v=0
        while d and not d&1: d>>=1; v-=1
        while n and not n&1: n>>=1; v+=1
        # series of n/d with d(0)=1
        out=[0]*L; dinv=[0]*L; dinv[0]=1
        db=[(d>>i)&1 for i in range(deg(d)+1)]
        for k in range(1,L):
            t=0
            for i in range(1,min(k,len(db)-1)+1):
                if db[i] and dinv[k-i]: t^=1
            dinv[k]=t
        nb=[(n>>i)&1 for i in range(deg(n)+1)] if n else []
        for k in range(L):
            t=0
            for i in range(min(k,len(nb)-1)+1):
                if nb[i] and dinv[k-i]: t^=1
            out[k]=t
        return v,out
    def __repr__(s): return f"F({pstr(s.n)} / {pstr(s.d)})"
def pstr(a):
    if a==0: return '0'
    return '+'.join(('1' if i==0 else ('x' if i==1 else f'x^{i}')) for i in range(deg(a)+1) if (a>>i)&1)
def factor_str(a):
    # trial factorization by irreducibles up to degree 8
    fs=[]; d=2
    irr=[]
    for p in range(2,1<<9):
        if all(divmod2(p,q)[1] for q in irr if deg(q)*2<=deg(p)): irr.append(p)
    for q in irr:
        while a and deg(a)>=deg(q) and divmod2(a,q)[1]==0:
            fs.append(pstr(q)); a=divmod2(a,q)[0]
    if a!=1: fs.append('['+pstr(a)+']')
    return ' * '.join(f'({f})' for f in fs) if fs else '1'
