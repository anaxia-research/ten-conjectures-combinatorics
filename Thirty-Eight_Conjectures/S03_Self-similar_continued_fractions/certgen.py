import os
# Build a certificate (finite table) for the J-fraction of Y with Y = M0(Y(x^b)) over F_p.
import sys, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from twolevel import concrete_sync, make_step
from trans import norm, try_emit, emit
from poly import *
def build(M0,b,p,nlet=20000):
    L,Ms,step=concrete_sync(M0,b,p,nlet)
    I=max(Ms)
    M=norm(M0,p); m=0
    while try_emit(M,b,p) is not None:
        M=emit(M,try_emit(M,b,p),p); m+=1
    c=m+1-b
    for i in range(1,I+1): assert len(step(Ms[i],L[i])[1])==b
    J=(I-c)//b-1
    P={}; F={}
    for j in range(1,I+1):
        P[(Ms[j],L[j])]=step(Ms[j],L[j])
    for j in range(1,J+1):
        key=(Ms[j],L[j]); A=Ms[b*j+c]
        assert F.get(key,A)==A; F[key]=A
    # closure as in twolevel (should add nothing new)
    changed=True
    while changed:
        changed=False
        for key in list(F):
            Bm,l=key; Bn,w=P[key]; A=F[key]; Ar=A
            for r in range(b):
                k2=(Ar,w[r])
                if k2 not in P: P[k2]=step(*k2); changed=True
                Ar=P[k2][0]
            for k3 in list(P):
                if k3[0]==Bn:
                    if k3 in F: assert F[k3]==Ar, 'F conflict'
                    else: F[k3]=Ar; changed=True
    for key in P:
        if key not in F: raise Exception('pair without F')
    states=sorted(set([k[0] for k in P]+[v[0] for v in P.values()]+list(F.values())),key=lambda M:(sum(len(e) for e in M),str(M)))
    name={s:'S%d'%i for i,s in enumerate(states)}
    cert={'p':p,'b':b,'M0':[list(e) for e in M0],'m':m,'initial_letters':[list(l) for l in L[1:m+1]],
          'M1':name[Ms[1]],
          'states':{name[s]:[list(e) for e in s] for s in states},
          'pairs':[{'state':name[k[0]],'letter':list(k[1]),'next':name[P[k][0]],'word':[list(x) for x in P[k][1]],'F':name[F[k]]} for k in sorted(P,key=lambda k:(name[k[0]],k[1]))]}
    return cert
if __name__=='__main__':
    exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'run_all.py')).read().split('for p in (3,7)')[0])
    systems={}
    systems['M3_p3_G']=((trim([1,1,0,2,1]),(),(),(1,)),5,3)
    r=trim([1,3,1]); systems['M1_p11_G']=((r,(),(),(1,)),5,11); systems['M1_p11_f']=((mul(r,xpow(4),11),(1,4),(),(1,)),5,11)
    for c in (2,3):
        r=trim([1,c]); systems['G2_p7_c%d_G'%c]=((r,(),(),(1,)),3,7); systems['G2_p7_c%d_f'%c]=((mul(r,xpow(2),7),(1,),(),(1,)),3,7)
    for p in (3,7):
        M0,c0=m2_M0(p); systems['M2_p%d_D'%p]=(M0,5,p)
    for k,(M0,b,p) in systems.items():
        cert=build(M0,b,p,nlet=20000 if p!=7 or b!=5 else 40000)
        json.dump(cert,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'%s.json')%k,'w'))
        print(k,'states',len(cert['states']),'pairs',len(cert['pairs']),'m',cert['m'])
