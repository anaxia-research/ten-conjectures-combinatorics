from rec import *
import sys
N=int(sys.argv[1]) if len(sys.argv)>1 else 13
for n in range(1,N+1):
    h,g=hg(n,t,x)
    print(n, sp.expand(h-direct(n,t,x))==0, sp.expand(g-gt_direct2(n,t,x))==0, flush=True)
