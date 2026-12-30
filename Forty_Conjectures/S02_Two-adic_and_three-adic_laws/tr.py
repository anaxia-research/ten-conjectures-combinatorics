import pickle
d=pickle.load(open('e2a.pkl','rb'))
E=d['E']
N=len(E)
# P_k in F2[mu] as int bitmask, k>=0
P=[0,0,0,0b10]
for k in range(4,400):
    v=P[k-2]^P[k-3]^P[k-4]
    P.append(v<<1)
Ze=[E[2*k] for k in range(N//2)]
T=0
for k,z in enumerate(Ze):
    if z: T^=P[k+1]
prec=(len(Ze))//4
mask=(1<<prec)-1
print('prec mu^',prec,'Tr(xZ) low bits:',bin(T&mask))
