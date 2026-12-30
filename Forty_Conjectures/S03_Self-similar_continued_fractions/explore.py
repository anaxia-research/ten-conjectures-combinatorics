import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trans import *
from collections import deque

def concrete_full(M0,B,p,nlet):
    M=norm(M0,p); L=[]; i=0; hist=[]
    while len(L)<nlet:
        let=try_emit(M,B,p)
        if let is not None:
            if let[1]==0: raise Exception('v=0 at %d'%len(L))
            L.append(let); M=emit(M,let,p)
        else:
            if i>=len(L): raise Exception('stuck')
            M=consume(M,L[i],B,p); i+=1
        hist.append((M,i,len(L)))
    return L,hist

def explore(M0,B,p,nlet=20000,W=3,CAP=8,start=None,maxstates=2000000,verbose=True):
    L,hist=concrete_full(M0,B,p,nlet)
    S=set(L); F=set(tuple(L[k:k+W]) for k in range(len(L)-W+1))
    # start state: first hist entry with i>=W-1
    for (M,i,o) in hist:
        if i>=W-1 and o>=W-1: break
    st=(M,tuple(L[i-(W-1):i]),tuple(L[o-(W-1):o]),min(o-i,CAP))
    seen={st}; q=deque([st]); mats=set()
    while q:
        M,ch,eh,d=q.popleft(); mats.add(M)
        let=try_emit(M,B,p)
        if let is not None:
            if let[1]==0: return ('FAIL v=0',M)
            if let not in S: return ('FAIL letter',let)
            w=eh+(let,)
            if w not in F: return ('FAIL window',w)
            ns=(emit(M,let,p),ch,w[1:],min(d+1,CAP))
            if ns not in seen: seen.add(ns); q.append(ns)
        else:
            if d<1: return ('FAIL d',M)
            for l in S:
                w=ch+(l,)
                if w in F:
                    ns=(consume(M,l,B,p),w[1:],eh,d-1)
                    if ns not in seen:
                        seen.add(ns); q.append(ns)
                        if len(seen)>maxstates: return ('TOO MANY',len(seen))
    return ('OK',len(seen),len(mats),len(S),len(F),(i,o))
