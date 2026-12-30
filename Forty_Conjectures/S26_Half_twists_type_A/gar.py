# Garside left normal form for positive braids in B_n (permutation braids as tuples)
import itertools, sys
def compose(p,q):  # p then q?  use convention: braid word w = s_i1 s_i2 ...; permutation acting on positions
    return tuple(p[q[i]] for i in range(len(p)))
def s(n,i):  # transposition of positions i,i+1 (0-based i)
    l=list(range(n)); l[i],l[i+1]=l[i+1],l[i]; return tuple(l)
def length(p):
    n=len(p); return sum(1 for i in range(n) for j in range(i+1,n) if p[i]>p[j])
def rdes(p): # right descents: l(p s_i)<l(p)
    return {i for i in range(len(p)-1) if p[i]>p[i+1]}
def ldes(p): # left descents: l(s_i p)<l(p): positions of values i,i+1 inverted
    inv=[0]*len(p)
    for k,v in enumerate(p): inv[v]=k
    return {i for i in range(len(p)-1) if inv[i]>inv[i+1]}
def word_to_simples(n,word):
    # greedy: multiply generators into simple factors (each generator = simple), then normalize
    return [s(n,i) for i in word]
def mul(p,q): return compose(p,q)
def normalize(n,fs):
    fs=[f for f in fs]
    changed=True
    while changed:
        changed=False
        for k in range(len(fs)-1):
            A,B=fs[k],fs[k+1]
            while True:
                bad=ldes(B)-rdes(A)
                if not bad: break
                i=min(bad); si=s(n,i)
                A=mul(A,si); B=mul(si,B); changed=True
            fs[k],fs[k+1]=A,B
        idn=tuple(range(n))
        fs=[f for f in fs if f!=idn]
    return fs
def halftwist(n,lo,hi): # strands lo..hi (1-based), generators lo..hi-1
    l=list(range(n)); seg=l[lo-1:hi]; l[lo-1:hi]=seg[::-1]; return tuple(l)
