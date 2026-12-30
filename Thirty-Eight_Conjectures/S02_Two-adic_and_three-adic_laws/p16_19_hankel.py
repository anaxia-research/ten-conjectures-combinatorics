import random
from fractions import Fraction
def val2dets(seq,N,p=2,prec=400):
    # exact Hankel determinants by fraction-free Bareiss leading minors (no pivot): use integer Bareiss with fallback
    out=[]
    for n in range(1,N+1):
        M=[[seq[i+j] for j in range(n)] for i in range(n)]
        s=1;pr=1;z=False
        for k in range(n-1):
            if M[k][k]==0:
                q=next((i for i in range(k+1,n) if M[i][k]),None)
                if q is None: z=True;break
                M[k],M[q]=M[q],M[k];s=-s
            for i in range(k+1,n):
                for j in range(k+1,n): M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])//pr
            pr=M[k][k]
        d=0 if z else s*M[-1][-1]
        if d==0: out.append(None);continue
        v=0
        while d%p==0: d//=p;v+=1
        out.append(v)
    return out
def G(rho,b,L):
    g=[1]+[0]*L; k=1
    while k<=L:
        h=[0]*(L+1)
        for e,c in enumerate(rho):
            if c and e*k<=L:
                for i in range(L+1-e*k): h[i+e*k]+=c*g[i]
        g=h;k*=b
    return g
nm=lambda n,m:min(n%m,-n%m)
random.seed(3)
for m in (2,3,4,8,16):
  for _ in range(4):
    t,u=random.randint(1,3),random.randint(1,3);q=2**(t+u+1)
    rho=[1]+[q*random.randint(-2,2) for _ in range(m+4)]
    rho[1]+=2**(t+u)*random.choice([1,3,-1]); rho[m]+=2**t*random.choice([1,3,-1,5])
    N=26;g=G(rho,2,2*N+2)
    a=val2dets(g,N);c=val2dets(g[1:],N)
    A=[t*(n-1)+u*min(nm(n,m),nm(n-1,m)) for n in range(1,N+1)]
    C=[t*n+u*nm(n,m) for n in range(1,N+1)]
    print(m,t,u,'A1',a==A,'C1',c==C)
print('--- C3,A4')
N=26
for _ in range(4):
    rho=[1]+[64*random.randint(-2,2) for _ in range(8)];rho[1]-=4;rho[2]-=4
    g=G(rho,2,2*N+2);c=val2dets(g[1:],N)
    print('C3',c==[3*n-1+[1,0,2,0][n%4] for n in range(1,N+1)])
    rho=[1]+[9*random.randint(-2,2) for _ in range(8)];rho[1]+=6;rho[3]+=6;rho[4]+=3
    g=G(rho,2,2*N+2);c=val2dets(g,N,3)
    print('A4',c==[n-1 for n in range(1,N+1)])
