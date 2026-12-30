import numpy as np
def rank_mod(M,p):
    M=np.array(M,dtype=np.int64)%p; r=0; rows,cols=M.shape
    for c in range(cols):
        piv=None
        nz=np.nonzero(M[r:,c])[0]
        if len(nz)==0: continue
        piv=r+nz[0]
        M[[r,piv]]=M[[piv,r]]
        inv=pow(int(M[r,c]),p-2,p)
        M[r]=(M[r]*inv)%p
        others=np.nonzero(M[:,c])[0]; others=others[others!=r]
        if len(others):
            M[others]=(M[others]-np.outer(M[others,c],M[r]))%p
        r+=1
        if r==rows: break
    return r
