# numeric exploration of conj E2 of 2612.42464: rho = 1+3x+9x^2 mod 16, f = xG
import sys
L=600
MOD=2**12
def mul(a,b,mod=MOD):
    r=[0]*L
    for i,ai in enumerate(a):
        if ai%mod==0: continue
        for j in range(0,L-i):
            r[i+j]=(r[i+j]+ai*b[j])%mod
    return r
def inv(a,mod=MOD):
    # a[0]=1
    r=[0]*L; r[0]=1
    for n in range(1,L):
        s=0
        for k in range(1,n+1):
            s+=a[k]*r[n-k]
        r[n]=(-s)%mod
    return r
def mahlerG(rho):
    G=[0]*L; G[0]=1
    # G = prod rho(x^{2^k})
    k=1
    while k<L:
        p=[0]*L
        for i,c in enumerate(rho):
            if i*k<L: p[i*k]=c%MOD
        G=mul(G,p)
        k*=2
    return G
rho=[1,3,9]
G=mahlerG(rho)
K=inv(G)
print('K mod 16 first',[c%16 for c in K[:12]])
U=K[:3]
Psi=[0]*L
for i in range(3,L):
    assert K[i]%4==0,(i,K[i])
    Psi[i-3]=(K[i]//4)
G0=mahlerG([1,1,1]); K0=inv(G0)
Psi0=[0]*L
for i in range(3,L):
    assert K0[i]%2==0
    Psi0[i-3]=K0[i]//2
assert all((Psi[i]-Psi0[i])%2==0 for i in range(L-3))
E=[((Psi[i]-Psi0[i])//2)%2 for i in range(L-3)]
print('E',''.join(map(str,E[:60])))
import pickle
pickle.dump(dict(Psi=Psi,Psi0=Psi0,E=E,K=K,K0=K0),open('e2a.pkl','wb'))
