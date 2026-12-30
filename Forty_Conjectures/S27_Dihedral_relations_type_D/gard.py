# Garside normal form in Artin monoid of type D_m via signed permutations
# generators indexed 0..m-1 in paper labelling: 0,1 leaves at 2; path 2-3-...-(m-1)
def gen(m,i):
    w=list(range(1,m+1))
    if i==0: w[0],w[1]=-2,-1
    elif i==1: w[0],w[1]=2,1
    else: w[i-1],w[i]=w[i],w[i-1]   # swap positions i,i+1 (1-based) for i>=2
    return tuple(w)
def comp(p,q):  # (p*q)(i)=p(q(i))
    def ap(p,x): return p[x-1] if x>0 else -p[-x-1]
    return tuple(ap(p,q[i]) for i in range(len(q)))
def inv(p):
    m=len(p); r=[0]*m
    for i,v in enumerate(p):
        if v>0: r[v-1]=i+1
        else: r[-v-1]=-(i+1)
    return tuple(r)
def length(w):
    m=len(w); L=0
    for i in range(m):
        for j in range(i+1,m):
            if w[i]>w[j]: L+=1
            if w[i]+w[j]<0: L+=1
    return L
def rdes(w):
    m=len(w); S=set()
    if w[0]+w[1]<0: S.add(0)
    if w[0]>w[1]: S.add(1)
    for i in range(2,m):
        if w[i-1]>w[i]: S.add(i)
    return S
def ldes(w): return rdes(inv(w))
def normalize(m,fs):
    fs=list(fs); idn=tuple(range(1,m+1)); G={i:gen(m,i) for i in range(m)}
    changed=True
    while changed:
        changed=False
        for k in range(len(fs)-1):
            A,B=fs[k],fs[k+1]
            while True:
                bad=ldes(B)-rdes(A)
                if not bad: break
                i=min(bad)
                A=comp(A,G[i]); B=comp(G[i],B); changed=True
            fs[k],fs[k+1]=A,B
        fs=[f for f in fs if f!=idn]
    return fs
def longest(m,J):
    # longest element of parabolic W_J: build by greedy multiplication
    G={i:gen(m,i) for i in J}; w=tuple(range(1,m+1))
    while True:
        ext=False
        for i in J:
            w2=comp(w,G[i])
            if length(w2)>length(w): w=w2; ext=True; break
        if not ext: return w
def word(m,ws): return [gen(m,i) for i in ws]
