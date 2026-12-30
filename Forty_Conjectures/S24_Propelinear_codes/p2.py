import itertools
def mul(a,b,n):
    x,s=a; y,t=b
    # sigma(v)_i = v_{sigma^{-1}(i)}; s as tuple: s[i]=image of i
    sy=[0]*n
    for i in range(n): sy[s[i]]=y[i]
    return (tuple((x[i]+sy[i])%2 for i in range(n)), tuple(s[t[i]] for i in range(n)))
def gen_group(gens,n):
    e=(tuple([0]*n),tuple(range(n)))
    G={e};fr=[e]
    while fr:
        nf=[]
        for a in fr:
            for g in gens:
                c=mul(a,g,n)
                if c not in G: G.add(c);nf.append(c)
        fr=nf
    return G
def cyc(n,*cs):
    s=list(range(n))
    for c in cs:
        for i in range(len(c)): s[c[i]]=c[(i+1)%len(c)]
    return tuple(s)
def vec(n,ones): return tuple(1 if i in ones else 0 for i in range(n))
def B4(n,off=0):
    g=(vec(n,[off]),cyc(n,(off,off+1,off+2,off+3)))
    h=(vec(n,[off+2]),cyc(n,(off+1,off+3)))
    return [g,h]
def Z4(n,off): return [(vec(n,[off]),cyc(n,(off,off+1)))]
def T1(n,off): return [(vec(n,[off]),tuple(range(n)))]
def Agrp(n,terms):
    # terms: list of (transposition (a,b), list of coords whose sum gives exponent)
    A=set()
    for x in itertools.product([0,1],repeat=n):
        cs=[t for t,co in terms if sum(x[c] for c in co)%2]
        A.add((x,cyc(n,*cs)))
    return A
def check(n,Bgens,terms):
    B=gen_group(Bgens,n); A=Agrp(n,terms)
    isgrpA=all(mul(a,b,n) in A for a in A for b in A)
    regB=len(B)==2**n and len({b[0] for b in B})==2**n
    inter=A&B
    inv=[b for b in B if mul(b,b,n)==(tuple([0]*n),tuple(range(n))) and b!=(tuple([0]*n),tuple(range(n)))]
    print(n,'|B|',len(B),'B regular',regB,'A group',isgrpA,'|A|',len(A),'|A∩B|',len(inter),'#inv(B)',len(inv))
    return B,A,inv
B,A,inv=check(4,B4(4),[((0,1),[0,1,2])])
for b in sorted(inv): print('  inv',b)
check(5,B4(5)+T1(5,4),[((0,1),[2]),((3,4),[3,4])])
check(6,B4(6)+Z4(6,4),[((0,1),[2]),((3,4),[5])])
check(7,B4(7)+Z4(7,4)+T1(7,6),[((0,1),[2]),((3,4),[3,4]),((5,6),[5,6])])
print()
n=4;B=gen_group(B4(4),4)
def cycstr(s):
    seen=set();out=''
    for i in range(len(s)):
        if i in seen or s[i]==i: continue
        c=[i];j=s[i]
        while j!=i: c.append(j);j=s[j]
        seen|=set(c); out+='('+' '.join(str(k+1) for k in c)+')'
    return out or 'id'
for b in sorted(B,key=lambda t:(t[0])):
    print(''.join(map(str,b[0])),cycstr(b[1]))
# also check g order and orbit of 0
