# polynomials over F2 as python ints (bit i = coeff of mu^i)
def mul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1;b>>=1
    return r
def sq(a): return mul(a,a)
MU=2
N=400
p={0:0,1:0,2:0,3:MU}
for k in range(4,N): p[k]=mul(MU,p[k-2]^p[k-3]^p[k-4])
p[-1]=1;p[-2]=1
r={}
for j in range(0,N//2-2):
    r[2*j+1]=p[j]^mul(MU,sq(p[j-1]^p[j-2]))
    r[2*j+2]=mul(MU,sq(p[j-1]))
def deg(a): return a.bit_length()-1
def val(a): return (a&-a).bit_length()-1 if a else None
for i in range(1,41): print(i,deg(r[i]),val(r[i]),bin(r[i])[2:][::-1][:30])
print('----')
def reduce(basis,v):
    # basis dict lead->vec (lead = highest bit)
    while v:
        h=v.bit_length()-1
        if h in basis: v^=basis[h]
        else: return v
    return 0
basis={}
def add(v):
    w=reduce(basis,v)
    if w: basis[w.bit_length()-1]=w; return True
    return False
add(MU)  # mu p_{-2}
for J in range(0,60):
    a=add(p[J]) 
    b=add(mul(MU,p[2*J-2])) if J>=1 else False
    print(J,J%4,'pJ new',a,'mu p_{2J-2} new',b,'dim',len(basis))
