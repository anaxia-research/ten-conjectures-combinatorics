import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import *
from functools import lru_cache

def make_step(B,p):
    cache={}
    def step(M,l):
        key=(M,l)
        if key in cache: return cache[key]
        M2=consume(M,l,B,p); w=[]
        while True:
            let=try_emit(M2,B,p)
            if let is None: break
            w.append(let); M2=emit(M2,let,p)
            if len(w)>50: break
        cache[key]=(M2,tuple(w)); return cache[key]
    return step

def concrete_sync(M0,B,p,nlet):
    """returns letters L (1-indexed list with None at 0), states Ms[i]=state just before consuming L[i] (i>=1)"""
    M=norm(M0,p); L=[None]; Ms={}
    # initial emissions
    while True:
        let=try_emit(M,B,p)
        if let is None: break
        if let[1]==0: raise Exception('v=0 initial')
        L.append(let); M=emit(M,let,p)
    step=make_step(B,p); i=1
    while len(L)<nlet:
        Ms[i]=M
        M,w=step(M,L[i])
        if any(v==0 for u,v in w): raise Exception('v=0')
        L.extend(w); i+=1
    return L,Ms,step

def twolevel(M0,B,p,nlet=20000,j0=None,verbose=True,maxT=3000000):
    L,Ms,step=concrete_sync(M0,B,p,nlet)
    I=max(Ms)
    # block structure: emitted positions after consuming i: find c with start(i)=B*i+c
    # compute start positions
    pos=len([x for x in L[1:]])  # not needed
    # recompute: number emitted before consuming i
    M=norm(M0,p); o=0
    while try_emit(M,B,p) is not None:
        let=try_emit(M,B,p); M=emit(M,let,p); o+=1
    starts={}; 
    for i in range(1,I+1):
        starts[i]=o+1; o+=len(step(Ms[i],L[i])[1])
    lens={i:len(step(Ms[i],L[i])[1]) for i in range(1,I+1)}
    if j0 is None:
        j0=next(j for j in range(1,I) if all(lens[k]==B for k in range(j,I+1)))
    c=starts[j0]-B*j0
    assert all(starts[i]==B*i+c for i in range(j0,I+1))
    # concrete seeds
    Jmax=(I-c)//B-1
    P=set((Ms[j],L[j]) for j in range(j0,I+1))
    T=set((Ms[B*j+c],Ms[j],L[j]) for j in range(j0,Jmax+1))
    # closure
    Pbyst={}
    for (m,l) in P: Pbyst.setdefault(m,set()).add(l)
    todo=list(T); checkedP=set()
    def addP(m,l):
        if (m,l) not in P:
            P.add((m,l)); Pbyst.setdefault(m,set()).add(l); return True
        return False
    newP=True
    while todo or newP:
        newP=False
        while todo:
            A,Bm,l=todo.pop()
            Bn,w=step(Bm,l)
            if len(w)!=B: return ('FAIL len',len(w))
            if any(v==0 for u,v in w): return ('FAIL v=0',)
            Ar=A
            for r in range(B):
                if addP(Ar,w[r]): newP=True
                Ar=step(Ar,w[r])[0]
            for l2 in list(Pbyst.get(Bn,())):
                t=(Ar,Bn,l2)
                if t not in T:
                    T.add(t); todo.append(t)
                    if len(T)>maxT: return ('TOO MANY',len(T),len(P))
        # new P entries may enable new T successors: rescan
        if newP:
            for (A,Bm,l) in list(T):
                Bn,w=step(Bm,l); Ar=A
                for r in range(B): Ar=step(Ar,w[r])[0]
                for l2 in list(Pbyst.get(Bn,())):
                    t=(Ar,Bn,l2)
                    if t not in T: T.add(t); todo.append(t)
            newP = bool(todo)
    # final check all P pairs
    for (m,l) in P:
        Mn,w=step(m,l)
        if len(w)!=B or any(v==0 for u,v in w): return ('FAIL P',len(w))
    proj={}
    inj=True
    for (A,Bm,l) in T:
        if (Bm,l) in proj and proj[(Bm,l)]!=A: inj=False
        proj[(Bm,l)]=A
    cover=set(proj)==P
    return ('OK',len(P),len(T),len(set(m for m,l in P)),j0,c,'inj',inj,'cover',cover,'letters',len(set(l for m,l in P)))
