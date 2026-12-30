# coefficient of prod z_k^p in prod_{i<j}(z_i+..+z_{j-1}), N=2p ; DP over intervals
import sys
from functools import lru_cache
from math import factorial
def coef(N,a):
    # intervals [i,j) with 1<=i<j<=N assign to k in [i,j); each k gets a[k] intervals
    from collections import defaultdict
    ivs=[(i,j) for i in range(1,N) for j in range(i+1,N+1)]
    # DP: state = tuple remaining counts; process intervals
    st={tuple(a):1}
    for (i,j) in ivs:
        ns=defaultdict(int)
        for s,c in st.items():
            for k in range(i,j):
                if s[k-1]>0:
                    t=list(s); t[k-1]-=1; ns[tuple(t)]+=c
        st=ns
    return st.get(tuple([0]*(N-1)),0)
c={1:1,2:2,3:90,4:586656,5:1915103977500}
for p in [1,2,3,4,5]:
    N=2*p
    W=1
    for k in range(N): W*=factorial(k)
    lam=c[p]*W//factorial(p)**(N-1)
    assert c[p]*W%factorial(p)**(N-1)==0
    v=coef(N,[p]*(N-1))
    print(p,lam,v,lam==v, v%p)
