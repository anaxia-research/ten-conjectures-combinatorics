def G_int(rho,b,N):
    G=[1]+[0]*(N-1); k=1
    while k<N:
        new=[0]*N
        for i,x in enumerate(G):
            if x:
                for j,y in enumerate(rho):
                    if i+j*k<N: new[i+j*k]+=x*y
        G=new; k*=b
    return G
