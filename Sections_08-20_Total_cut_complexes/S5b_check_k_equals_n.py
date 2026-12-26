"""k = n: H_{2n-3}(D_n) = coker and H_{2n-2}(D_n) = (kernel, corrected) of the map
 F[closed colourings of C_{n-1}] -> U^{(n-1)},  phi -> tensor of (r_{phi_i} - r_{phi_{i+1}}),
compared with directly computed homology (file direct.txt, from topp.cpp) and, in characteristic 0, with the closed formula."""
import itertools,re
from math import comb,gcd
def rank(rows,P):
    piv={};r=0
    for x in rows:
        while x:
            h=max(x)
            if h not in piv:
                i=pow(x[h],-1,P);piv[h]={a:b*i%P for a,b in x.items()};r+=1;break
            c=x[h]
            for a,b in piv[h].items():
                y=(x.get(a,0)-c*b)%P
                if y:x[a]=y
                else:x.pop(a,None)
    return r
def data(n,m,pi,P):          # returns dim H_{2n-3}, dim H_{2n-2}
    N=n-1;ip={pi[c]:c for c in range(m)}
    cols=[f for f in itertools.product(range(m),repeat=N) if all(f[i]!=f[i+1] for i in range(N-1)) and ip[f[-1]]!=f[0]]
    rows=[]
    for f in cols:           # coordinates of U: r_1..r_{m-1} coefficients (coordinate 0 dropped)
        x={0:1}
        for a,b in [(f[i],f[i+1]) for i in range(N-1)]+[(ip[f[-1]],f[0])]:
            y={}
            for k,v in x.items():
                if a:y[k*(m-1)+a-1]=y.get(k*(m-1)+a-1,0)+v
                if b:y[k*(m-1)+b-1]=y.get(k*(m-1)+b-1,0)-v
            x=y
        rows.append({k:v%P for k,v in x.items() if v%P})
    r=rank(rows,P)
    fix=sum(pi[c]==c for c in range(m));two=sum(pi[pi[c]]==c!=pi[c] for c in range(m))//2
    return (m-1)**N-r, len(cols)-r-(comb(fix,2) if n%2 else two)
def L(j,x): 
    s=sum((-1)**(i*(j-1))*x**gcd(i,j) for i in range(j));assert s%j==0;return s//j
def Q(N,x): return sum((-1)**(N-j)*(L(j,x)+(x if j%2==0 else 0)) for j in range(1,N+1))
def closed(n,m):
    x=m-1;q=Q(n-1,x);return q,q-(-1)**n*x-(comb(m,2) if n%2 else 0)
bad=0
print("direct homology versus the linear map")
for line in open('direct.txt'):
    a=re.match(r"F_(\d+) n=(\d+) m=(\d+) pi=(\d+):(.*)",line);p,n,m=map(int,a.groups()[:3]);pi=[int(c) for c in a.group(4)]
    h={int(i):int(b) for i,b in re.findall(r"H_(\d+)=(\d+)",a.group(5))}
    q=data(n,m,pi,p);ok=set(h)<={2*n-3,2*n-2} and (h.get(2*n-3,0),h.get(2*n-2,0))==q;bad+=not ok
    print("ok" if ok else "MISMATCH",line.strip(),"map:",q)
print("closed formula (characteristic 0; computed modulo 1000003)")
for n,m in [(n,3) for n in range(3,12)]+[(n,4) for n in range(3,8)]+[(n,5) for n in range(3,7)]+[(4,6),(5,6),(6,6),(4,7),(5,7)]:
    q=data(n,m,list(range(m)),1000003);ok=q==closed(n,m);bad+=not ok;print("ok" if ok else "MISMATCH",n,m,q,closed(n,m),flush=True)
print("larger values of H_{2n-2} from zz_more.txt")
for line in open('zz_more.txt'):
    a=re.match(r"n=(\d+) m=(\d+).*Z=(\d+)",line);n,m,z=map(int,a.groups());ok=closed(n,m)[1]==z;bad+=not ok;print("ok" if ok else "MISMATCH",n,m,z)
print("ALL OK" if not bad else "FAIL")
