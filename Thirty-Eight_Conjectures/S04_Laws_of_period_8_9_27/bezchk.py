import os
import pickle
d=pickle.load(open('k1conv.pkl','rb')); q=d['q']
f=pickle.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'k1cf.pkl'),'rb'))['f']
def monic(f_): iv=pow(f_[-1],-1,3); return [(x*iv)%3 for x in f_]
def co(f_,i): return f_[i] if 0<=i<len(f_) else 0
def inv_mod3(B):
    n=len(B); M=[[x%3 for x in row]+[1 if i==j else 0 for j in range(n)] for i,row in enumerate(B)]
    for col in range(n):
        piv=next(r for r in range(col,n) if M[r][col]%3)
        M[col],M[piv]=M[piv],M[col]
        iv=pow(M[col][col],-1,3); M[col]=[(x*iv)%3 for x in M[col]]
        for r in range(n):
            if r!=col and M[r][col]%3:
                fc=M[r][col]; M[r]=[(a-fc*b)%3 for a,b in zip(M[r],M[col])]
    return [row[n:] for row in M]
for J in (24,48):
    A=monic(q[J]); C=monic(q[J-1]); S=len(A)-1
    h=sum(co(C,i)*f[i+S-1] for i in range(S))%3
    Bi=inv_mod3([[f[i+l] for l in range(S)] for i in range(S)])
    hinv=pow(h,-1,3)
    ok=True
    for i in range(S):
        for j in range(S):
            val=sum((co(A,i+j+1-c)*co(C,c)-co(A,c)*co(C,i+j+1-c)) for c in range(0,min(i,j)+1))*hinv%3
            if val!=Bi[i][j]: ok=False
    print('S=',S,'h_{S-1} mod 3 =',h,' Bezoutian formula equals inverse:',ok)
