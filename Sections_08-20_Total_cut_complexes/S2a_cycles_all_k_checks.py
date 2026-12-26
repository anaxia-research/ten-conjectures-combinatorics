import itertools, random, sys, subprocess, re
from math import comb
sys.setrecursionlimit(10000)
def betti(faces,p=2):  # faces: iterable of bitmasks forming a complex (incl. empty). reduced betti GF(2)
    lv={}
    for f in faces: lv.setdefault(bin(f).count('1'),[]).append(f)
    # greedy element matching reduction is not used here: plain ranks
    rk={}
    D=max(lv)
    for d in range(1,D+1):
        idx={f:i for i,f in enumerate(lv[d-1])}; piv={}; r=0
        for f in lv[d]:
            x=0;g=f
            while g: b=g&-g; g^=b; x^=1<<idx[f^b]
            while x:
                h=x.bit_length()-1
                if h in piv: x^=piv[h]
                else: piv[h]=x;r+=1;break
        rk[d]=r
    return {d-1:len(lv[d])-rk.get(d,0)-rk.get(d+1,0) for d in lv if len(lv[d])-rk.get(d,0)-rk.get(d+1,0)}
def alphas(N,adj):
    al=bytearray(1<<N)
    for s in range(1,1<<N):
        b=s.bit_length()-1;r=s^(1<<b);al[s]=max(al[r],1+al[r&~adj[b]])
    return al
def path(N,m):
    adj=[0]*(N*m)
    def e(a,b): adj[a]|=1<<b;adj[b]|=1<<a
    for i in range(N):
        for a in range(m):
            for b in range(a+1,m): e(i*m+a,i*m+b)
            if i+1<N: e(i*m+a,i*m+m+a)
    return adj
def cyc(n,m,pi):
    adj=path(n,m)
    for c in range(m):
        a=(n-1)*m+pi[c]; adj[a]|=1<<c; adj[c]|=1<<a
    return adj
def formula(n,m,k,f): return sum(comb(n,i)*(m-1)**i for i in range(max(0,2*k-n),k)) + ((-1)**n*(f-1)*comb(n-1,2*k-1-n) if 2*k-1-n>=0 else 0)
ok=True
print("A. signed count over all k<n, all twists (formula vs brute force)")
for n,m in [(3,2),(4,2),(5,2),(6,2),(7,2),(3,3),(4,3),(5,3),(6,3),(3,4),(4,4),(3,5)]:
    for pi in itertools.permutations(range(m)):
        al=alphas(n*m,cyc(n,m,pi)); s=[0]*(n+2)
        for x in range(1<<(n*m)): s[al[x]]+=1-2*(bin(x).count('1')&1)
        f=sum(pi[c]==c for c in range(m)); tw=sum(pi[pi[c]]==c!=pi[c] for c in range(m))//2
        for k in range(1,n+1):
            b=sum(s[:k]); F=formula(n,m,k,f)+((comb(f,2) if n%2 else tw) if k==n else 0)
            if b!=F: ok=False;print("  MISMATCH",n,m,pi,k,b,F)
        if m==5 and pi[0]>0: break
print("  ok" if ok else "  FAIL")
print("B. Betti numbers of D_k(C_n^pi x K_m), k=n included")
for n,m,pi in [(3,3,(0,1,2)),(3,3,(1,2,0)),(3,3,(1,0,2)),(4,3,(0,1,2)),(4,3,(1,2,0)),(4,3,(1,0,2)),(3,4,(0,1,2,3)),(5,2,(0,1)),(5,2,(1,0)),(6,2,(0,1)),(3,4,(1,0,3,2)),(3,4,(1,2,3,0))]:
    al=alphas(n*m,cyc(n,m,pi)); f=sum(pi[c]==c for c in range(m))
    print(f"  n={n} m={m} pi={pi}:",{k:betti([s for s in range(1<<(n*m)) if al[s]<k]) for k in range(2,n+1)},"formula",[formula(n,m,k,f) for k in range(2,n)],flush=True)
print("C. Omega_N^k(S): homology only in degree 2k-3 for k<N, random S (faces = partial matchings)")
random.seed(1)
def omega(N,m,k,S,al,adj):
    out=[]
    n=N*m
    ind={s for s in range(1<<n) if bin(s).count('1')==k and al[s]==k}
    for s in range(1<<n):
        if al[s]<k: out.append(s)
        elif al[s]==k:
            T=set();good=True
            for I in ind:
                if I&~s: continue
                a=[c for c in range(m) if I>>((N-1)*m+c)&1]; b=[c for c in range(m) if I>>c&1]
                if not a or not b: good=False;break
                T.add((a[0],b[0]))
            if good and any(T<=F for F in S): out.append(s)
    return out
for N,m,ks,tr in [(2,3,[2],6),(3,3,[2,3],8),(3,2,[2],4),(4,2,[2,3],6),(5,2,[3,4],4),(4,3,[2,3],5)]:
    adj=path(N,m);al=alphas(N*m,adj);bad=0;top=set()
    for k in ks:
        for _ in range(tr):
            S=[frozenset()]
            for _ in range(random.randint(1,6)):
                q=random.randint(1,m);S.append(frozenset(zip(random.sample(range(m),q),random.sample(range(m),q))))
            B=betti(omega(N,m,k,S,al,adj))
            if k<N and set(B)-{2*k-3}: bad+=1
            if k==N: top|=set(B)
    print(f"  N={N} m={m} k={ks} trials {tr} each: violations for k<N: {bad}; degrees seen at k=N: {sorted(top)}",flush=True)
