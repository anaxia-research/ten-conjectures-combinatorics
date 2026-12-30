import sys
exec(open('explore.py').read().split("q={-1:[],0:[1]}")[0])
MODP=81
G81=mahler3(rho,800,MODP); f81=[0]+G81[:799]
def solve_modpk(B,c,pk):
    # solve B x = c mod pk (B invertible mod 3) by Gaussian elimination with unit pivots
    n=len(B); M=[[x%pk for x in row]+[c[i]%pk] for i,row in enumerate(B)]
    for col in range(n):
        piv=None
        for r in range(col,n):
            if M[r][col]%3: piv=r;break
        if piv is None: return None
        M[col],M[piv]=M[piv],M[col]
        iv=pow(M[col][col],-1,pk)
        M[col]=[(x*iv)%pk for x in M[col]]
        for r in range(n):
            if r!=col and M[r][col]%pk:
                fct=M[r][col]
                M[r]=[(a-fct*b)%pk for a,b in zip(M[r],M[col])]
    return [M[i][n] for i in range(n)]
def orthP(s,pk=MODP):
    B=[[f81[i+l] for l in range(s)] for i in range(s)]
    c=[-f81[i+s] for i in range(s)]
    x=solve_modpk(B,c,pk)
    return x+[1]
def L81(P,shift=0): return sum(c*f81[m+shift] for m,c in enumerate(P) if m+shift>=0)%MODP
for m in range(1,int(sys.argv[1])):
    P9=orthP(9*m); P27=orthP(27*m)
    h9=L81([0]*0+[ (P9[i]) for i in range(len(P9))],0)
    h9=sum(P9[i]*sum(P9[l]*f81[i+l] for l in range(len(P9))) for i in range(len(P9)))%MODP
    h27=sum(P27[i]*sum(P27[l]*f81[i+l] for l in range(len(P27))) for i in range(len(P27)))%MODP
    P9z3=[0]*(27*m+1)
    for i,c in enumerate(P9): P9z3[3*i]=c
    diff=[(a-b)%MODP for a,b in zip(P27,P9z3)]
    vd=min([ (3 if x%27==0 else 2 if x%9==0 else 1 if x%3==0 else 0) for x in diff if x%81]+[9])
    Lm1=sum(P9[n]*f81[n-1] for n in range(1,len(P9)))%MODP
    print(m,'h9',h9,'h27',h27,'min val of P27-P9(z^3):',vd,' P9(0)',P9[0]%27,' L(z^-1 P9)',Lm1%27)
