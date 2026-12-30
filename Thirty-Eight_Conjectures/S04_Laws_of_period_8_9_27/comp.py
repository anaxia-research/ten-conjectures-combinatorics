import sys
exec(open('orth.py').read().split("for m in range(1,int(sys.argv[1])):")[0])
def inv_mod3(B):
    n=len(B); M=[[x%3 for x in row]+[1 if i==j else 0 for j in range(n)] for i,row in enumerate(B)]
    for col in range(n):
        piv=None
        for r in range(col,n):
            if M[r][col]%3: piv=r;break
        M[col],M[piv]=M[piv],M[col]
        iv=pow(M[col][col],-1,3); M[col]=[(x*iv)%3 for x in M[col]]
        for r in range(n):
            if r!=col and M[r][col]%3:
                fct=M[r][col]; M[r]=[(a-fct*b)%3 for a,b in zip(M[r],M[col])]
    return [row[n:] for row in M]
for m in range(1,int(sys.argv[1])):
    s=9*m; S=27*m
    P=orthP(s)
    h=sum(P[i]*sum(P[l]*f81[i+l] for l in range(len(P))) for i in range(len(P)))%81
    lam=sum(P[n]*f81[n-1] for n in range(1,len(P)))%81
    Bi=inv_mod3([[f81[i+l] for l in range(S)] for i in range(S)])
    b11=Bi[1][1]; b1a=Bi[1][S-2]; b1b=Bi[1][S-1]; tt=(Bi[S-2][S-2]+Bi[S-2][S-1]+Bi[S-1][S-1])%3
    lp=(lam//3)%3 if lam%3==0 else None; hp=(h//3)%3
    P0=P[0]%3
    Psi=(P0*lp - lp*lp*b11 - lp*hp*(b1a-b1b) - hp*hp*tt)%3
    P27=orthP(S); h27=sum(P27[i]*sum(P27[l]*f81[i+l] for l in range(len(P27))) for i in range(len(P27)))%81
    print(m,'P0',P0,'lam mod 27',lam%27,'lam\'',lp,'h\'',hp,'b11',b11,'b1(S-2)-b1(S-1)',(b1a-b1b)%3,'top',tt,'Psi',Psi,'h27/9 mod3',(h27//9)%3 if h27%9==0 else 'x',flush=True)
