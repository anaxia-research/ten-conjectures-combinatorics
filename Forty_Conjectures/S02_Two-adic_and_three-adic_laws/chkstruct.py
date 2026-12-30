import pickle
L=400; MOD=1<<16
d=pickle.load(open('e2a.pkl','rb'))
Psi=[c%MOD for c in d['Psi'][:L]]
def mul(a,b):
    r=[0]*L
    for i,x in enumerate(a):
        if x%MOD==0: continue
        for j in range(L-i):
            r[i+j]=(r[i+j]+x*b[j])%MOD
    return r
def inv(a):
    r=[0]*L; r[0]=pow(a[0],-1,MOD)
    for n in range(1,L):
        s=sum(a[k]*r[n-k] for k in range(1,min(n,len(a)-1)+1))
        r[n]=(-s*r[0])%MOD
    return r
def poly(c): 
    r=[0]*L
    for i,x in enumerate(c): r[i]=x%MOD
    return r
rho0=poly([1,1,1]); p=poly([1,2,2])
rp_inv=inv(mul(rho0,p))
Gam=[0]*L; Gam[0]=1
for it in range(L):
    g2=mul(Gam,Gam); x3pg2=[0,0,0]+mul(p,g2)[:L-3]
    num=[(a-b)%MOD for a,b in zip(poly([1,2,2,2]),x3pg2)]
    new=mul(num,rp_inv)
    if new==Gam: break
    Gam=new
print('Gamma',[ (c if c<MOD//2 else c-MOD) for c in Gam[:13]])
assert all((Psi[i]-Gam[i])%2==0 for i in range(L))
Dl=[((Psi[i]-Gam[i])//2)%2 for i in range(L)]
Gb=[c%2 for c in Gam]
# check rho0*D + x^3 D^2 = T^2 + x (T+x^2)^2 + x + x*Gb, T = x^2 Gb/rho0
def m2(a,b):
    r=[0]*L
    for i,x in enumerate(a):
        if x:
            for j in range(L-i):
                if b[j]: r[i+j]^=1
    return r
def sq(a):
    r=[0]*L
    for i,x in enumerate(a):
        if x and 2*i<L: r[2*i]=1
    return r
def inv2(a):
    r=[0]*L; r[0]=1
    for n in range(1,L):
        s=0
        for k in range(1,n+1):
            if k<len(a) and a[k] and r[n-k]: s^=1
        r[n]=s
    return r
def sh(a,k): return ([0]*k+a)[:L]
def add(*xs):
    r=[0]*L
    for a in xs:
        r=[u^v for u,v in zip(r,a)]
    return r
r0=[1,1,1]+[0]*(L-3)
lhs=add(m2(r0,Dl),sh(sq(Dl),3))
T=m2(sh(Gb,2),inv2(r0))
x2=[0]*L; x2[2]=1; x1=[0]*L; x1[1]=1
rhs=add(sq(T),sh(sq(add(T,x2)),1),x1,sh(Gb,1))
M=L-10
print('Delta eq ok:',lhs[:M]==rhs[:M])
Z=[Dl[2*k] for k in range(L//2)]
# C_i: C0=1, C1=rho0, C_{i+2}=rho0 C_{i+1} + x^8 C_i
C=[[1],[1,1,1]]
def pm(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: r[i+j]^=1
    return r
def padd(a,b):
    n=max(len(a),len(b)); a=a+[0]*(n-len(a)); b=b+[0]*(n-len(b))
    return [u^v for u,v in zip(a,b)]
for i in range(2,60): C.append(padd(pm([1,1,1],C[-1]),[0]*8+C[-2]))
Dv=[]
for i in range(0,(L//2-3)//4):
    s=0
    for l,c in enumerate(C[i]):
        k=4*i+2-l
        if c and 0<=k<len(Z): s^=Z[k]
    Dv.append(s)
print('D_{4i+3}:',''.join(map(str,Dv)))
