# polynomials over F_p as tuples (low -> high), no trailing zeros
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return tuple(a)
def add(a,b,p):
    n=max(len(a),len(b)); r=[0]*n
    for i,x in enumerate(a): r[i]=x
    for i,x in enumerate(b): r[i]=(r[i]+x)%p
    return trim(r)
def neg(a,p): return tuple((-x)%p for x in a)
def sub(a,b,p): return add(a,neg(b,p),p)
def mul(a,b,p):
    if not a or not b: return ()
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                r[i+j]=(r[i+j]+x*y)%p
    return trim(r)
def scal(c,a,p): return trim([(c*x)%p for x in a])
def val(a):
    for i,x in enumerate(a):
        if x: return i
    return 10**9
def deg(a): return len(a)-1
def divmod_(a,b,p):
    a=list(a); q=[0]*max(0,len(a)-len(b)+1)
    inv=pow(b[-1],p-2,p)
    while len(a)>=len(b) and a:
        c=(a[-1]*inv)%p; s=len(a)-len(b); q[s]=c
        for j,y in enumerate(b): a[s+j]=(a[s+j]-c*y)%p
        a=list(trim(a))
    return trim(q),trim(a)
def gcd(a,b,p):
    while b:
        a,b=b,divmod_(a,b,p)[1]
    if a:
        inv=pow(a[-1],p-2,p); a=scal(inv,a,p)
    return a
def subs_pow(a,b):  # a(x^b)
    if not a: return ()
    r=[0]*(b*(len(a)-1)+1)
    for i,x in enumerate(a): r[b*i]=x
    return tuple(r)
def xpow(k,c=1): return tuple([0]*k+[c])
def series_div(a,b,n,p):  # a/b mod x^n, b(0)!=0
    inv=pow(b[0],p-2,p); r=[0]*n; a=list(a)+[0]*n
    for i in range(n):
        c=(a[i]*inv)%p; r[i]=c
        if c:
            for j,y in enumerate(b):
                if i+j<n: a[i+j]=(a[i+j]-c*y)%p
    return r
