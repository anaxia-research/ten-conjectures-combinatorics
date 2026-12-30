import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import *
def P(c,p): return trim([x%p for x in c])
def m2_M0(p):
    if p==3: eps=-1; sig=P([0,-1,0,1],3)
    else: eps=1; sig=P([0,0,-1,1,-1],7)
    one_m=P([1,-eps],p); sig1=sig[1] if len(sig)>1 else 0
    N0=add(mul(mul(one_m,one_m,p),sig,p), scal(sig1,P([0,-1,0,0,0,1],p),p),p)
    assert N0[0]==0 and (len(N0)<2 or N0[1]==0)
    N0=N0[2:]; c=N0[0]; ci=pow(c,p-2,p)
    return ( mul(one_m,xpow(8),p), scal(ci,N0,p), (), P([1,0,0,0,0,-eps],p) ), c
for p in (3,7):
    M0,c=m2_M0(p); print('M2 p=%d D(0)=%d'%(p,c), M0)
    for W in (3,4,5):
        r=explore(M0,5,p,nlet=6000,W=W); print(' W',W,r)
        if r[0]=='OK': break
