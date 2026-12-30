from fractions import Fraction as F
from math import gcd
best=[]
for Q in range(1,400):
    for P in range(Q+1,7*Q):
        E=P*P-19*Q*Q
        ys=[2*(8*Q-P),2*(13*Q-P),3*(7*Q+P),42*Q]
        g=0
        for y in ys: g=gcd(g,y)
        # r = num/den with den | g -> minimal r = 1/g' for g'|g ; r=a/b, need b | g*a... choose r=1/b with b|g
        for b in range(1,g+1):
            if g%b: continue
            r=F(1,b)
            if r in (F(1,2),F(1,3),F(1,5)): continue
            val=8*r*abs(E)
            best.append((val,P,Q,b,E))
best.sort()
print(best[:15])
