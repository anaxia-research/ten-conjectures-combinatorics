import pickle
d=pickle.load(open('e2a.pkl','rb'))
E=d['E']; Psi0=d['Psi0']
N=len(E)-10
R=[0]*N
for i in range(N):
    s=E[i]
    if i>=1: s+=E[i-1]
    if i>=2: s+=E[i-2]
    if i>=3 and (i-3)%2==0: s+=E[(i-3)//2]
    R[i]=s%2
ps=[c%2 for c in Psi0]
D=[(R[i]-(ps[i-1] if i>=1 else 0))%2 for i in range(N)]
print('R',''.join(map(str,R[:50])))
print('R - x Psi0bar',''.join(map(str,D[:50])), 'nonzero idx', [i for i in range(N) if D[i]][:20])
