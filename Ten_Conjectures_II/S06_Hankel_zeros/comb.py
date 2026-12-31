import sys
def inA(n,d):
    for l in range(d+1, n.bit_length()+3):
        q,r=divmod(l,d)
        if r==0: q,r=q-1,d
        z=2**r*(2**(q*d)-1)//(2**d-1)-(2 if r<d else 1)
        # s odd with 2^l s - z - 1 < n <= 2^l s + z + 1
        s0=max(1,(n-z-1)//2**l - 1)
        for s in range(s0, s0+4):
            if s%2==1 and 2**l*s-z-1 < n <= 2**l*s+z+1: return True
    return False
def runs(m):
    b=bin(m)[2:]; R=[]; i=0
    while i<len(b):
        j=i
        while j<len(b) and b[j]==b[i]: j+=1
        R.append(j-i); i=j
    return R   # top to bottom
def C(n,d):
    R=runs(n-1)
    if any(L>d for L in R): return False
    idx=[i for i,L in enumerate(R) if L==d]
    if not idx: return True
    if len(idx)>1: return False
    return idx[0]>=len(R)-2
N=int(sys.argv[1]); bad=0
for d in range(2,10):
    mism=[n for n in range(5,N+1) if C(n,d)==inA(n,d)]
    print(d, 'mismatches', len(mism), mism[:10]); bad+=len(mism)
