import sympy as sp, itertools, random
def T_struct(n,k,lam):
    # structure constants C[a][b][c]: e_a e_b = sum_c C e_c
    C=[[[0]*n for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            C[a][b][k[a][b]]+=lam[a][b]
    return C
def differential_rank(n,k,lam,mode):
    C=T_struct(n,k,lam)
    cols=[]
    # X directions
    for p in range(n):
        for q in range(n):
            # X = E_pq : X e_q = e_p
            D=[[[0]*n for _ in range(n)] for _ in range(n)]
            for a in range(n):
                for b in range(n):
                    # X T(e_a,e_b)
                    D[a][b][p]+=C[a][b][q]
                    # - T(X e_a, e_b): X e_a = e_p if a==q
                    if a==q:
                        for c in range(n): D[a][b][c]-=C[p][b][c]
                    if b==q:
                        for c in range(n): D[a][b][c]-=C[a][p][c]
            cols.append([D[a][b][c] for a in range(n) for b in range(n) for c in range(n)])
    # mu directions
    pairs=[]
    if mode=='gen': pairs=[(a,b) for a in range(n) for b in range(n)]
    elif mode=='com': pairs=[(a,b) for a in range(n) for b in range(a,n)]
    else: pairs=[(a,b) for a in range(n) for b in range(a+1,n)]
    for (a,b) in pairs:
        D=[[[0]*n for _ in range(n)] for _ in range(n)]
        D[a][b][k[a][b]]+=1
        if mode=='com' and a!=b: D[b][a][k[b][a]]+=1
        if mode=='anti': D[b][a][k[b][a]]-=1
        cols.append([D[x][y][z] for x in range(n) for y in range(n) for z in range(n)])
    M=sp.Matrix(cols).T
    return M.rank(), len(cols)
for n in range(2,7):
    kz=[[ (a+b)%n for b in range(n)] for a in range(n)]
    # general Z/n design: lam[a][0]=alpha_a=a, lam[0][t]=0, others 0
    lam=[[0]*n for _ in range(n)]
    for a in range(n): lam[a][0]=a
    r,_=differential_rank(n,kz,lam,'gen'); print(n,'gen',r,2*n*n-n)
    lam=[[0]*n for _ in range(n)]
    for a in range(n): lam[a][0]=a+1; lam[0][a]=a+1
    r,_=differential_rank(n,kz,lam,'com'); print(n,'com',r,(3*n*n-n)//2)
    if n>=3:
        k0=[[0]*n for _ in range(n)]
        lam=[[0]*n for _ in range(n)]
        for j in range(1,n):
            k0[0][j]=j; k0[j][0]=j; lam[0][j]=j; lam[j][0]=-j
        for i in range(1,n):
            for j in range(i+1,n):
                lam[i][j]=1; lam[j][i]=-1
        r,_=differential_rank(n,k0,lam,'anti'); print(n,'anti',r,(3*n*n-3*n)//2)
        r,_=differential_rank(n,k0,lam,'gen'); print(n,'anti-pt in gen',r,2*n*n-n)
