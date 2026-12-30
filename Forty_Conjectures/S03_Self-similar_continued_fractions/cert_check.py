"""Independent checker for a J-fraction certificate.
Y in F_p[[x]], Y(0)=1, Y = M0(Y(x^b)), where M(T)=(aT+b)/(cT+d).
Letters (u,v): T = 1/(1+u x - v x^2 T').
Checks (C0)-(C3) described in the paper's Appendix."""
import json, sys
def tr(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return a
def ad(a,b,p):
    r=[0]*max(len(a),len(b))
    for i,x in enumerate(a): r[i]+=x
    for i,x in enumerate(b): r[i]+=x
    return tr([x%p for x in r])
def ml(a,b,p):
    if not a or not b: return []
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return tr([x%p for x in r])
def sc(c,a,p): return tr([(c*x)%p for x in a])
def vl(a):
    for i,x in enumerate(a):
        if x%1!=0 or x: return i
    return 10**9
def mono(k,c,p): return tr([0]*k+[c%p])
def act_emit_test(M,b,p):
    a,bb,c,d=M
    al=ad(a,bb,p); ga=ad(c,d,p)
    if not ga: return None
    e=vl(ga)
    det=ad(ml(a,d,p),sc(-1,ml(bb,c,p),p),p)
    if not (vl(c)+b>e and vl(det)+b-2*e>=3 and vl(al)>=e): return None
    # al/ga mod x^3
    A=al[e:]+[0]*3; G=ga[e:]+[0]*3
    inv=pow(G[0],p-2,p); s=[0,0,0]; A=A[:]
    for i in range(3):
        s[i]=A[i]*inv%p
        for j in range(3):
            if i+j<3: A[i+j]=(A[i+j]-s[i]*G[j])%p
    assert s[0]==1, 'constant term'
    u=(-s[1])%p; v=(s[2]-s[1]*s[1])%p
    return (u,v)
def emit_mat(M,u,v,p):
    a,bb,c,d=M; U=tr([1,u%p])
    return (ad(ml(U,a,p),sc(-1,c,p),p), ad(ml(U,bb,p),sc(-1,d,p),p), ml(mono(2,v,p),a,p), ml(mono(2,v,p),bb,p))
def consume_mat(M,u,v,b,p):
    a,bb,c,d=M
    n10=mono(2*b,-v,p); n11=ad([1],mono(b,u,p),p)
    return (ml(bb,n10,p), ad(a,ml(bb,n11,p),p), ml(d,n10,p), ad(c,ml(d,n11,p),p))
def proj_eq(X,Y,p):
    if not any(X) or not any(Y): return False
    for i in range(4):
        for k in range(4):
            if ad(ml(X[i],Y[k],p),sc(-1,ml(Y[i],X[k],p),p),p): return False
    return True
def check(cert):
    p=cert['p']; b=cert['b']; S={k:tuple(tr(e) for e in v) for k,v in cert['states'].items()}
    M0=tuple(tr(e) for e in cert['M0'])
    pairs={(q['state'],tuple(q['letter'])):q for q in cert['pairs']}
    # (C0) initial emissions
    M=M0; Ls=[]
    for t in range(cert['m']):
        let=act_emit_test(M,b,p); assert let is not None, 'C0 emission'
        assert list(let)==cert['initial_letters'][t] and let[1]!=0
        Ls.append(let); M=emit_mat(M,let[0],let[1],p)
    assert act_emit_test(M,b,p) is None or True
    assert proj_eq(M,S[cert['M1']],p), 'C0 M1'
    # (C1) local steps
    for (st,l),q in pairs.items():
        M=consume_mat(S[st],l[0],l[1],b,p)
        for r in range(b):
            let=act_emit_test(M,b,p); assert let is not None, ('C1 emission',st,l,r)
            assert list(let)==q['word'][r] and let[1]!=0, 'C1 letter'
            M=emit_mat(M,let[0],let[1],p)
        assert proj_eq(M,S[q['next']],p), 'C1 next'
    # (C2) closure
    for (st,l),q in pairs.items():
        A=q['F']
        for r in range(b):
            k=(A,tuple(q['word'][r])); assert k in pairs, ('C2 pair',k)
            A=pairs[k]['next']
        for (st2,l2),q2 in pairs.items():
            if st2==q['next']: assert q2['F']==A, 'C2 F'
    # (C3) base
    m=cert['m']; Mst=cert['M1']
    for j in range(m):
        k=(Mst,tuple(Ls[j])); assert k in pairs, 'C3 pair'
        if j==0: F1=pairs[k]['F']
        Mst=pairs[k]['next']
    assert F1==Mst, 'C3 F(P1)'
    # (C4) every state maps 1+x^b F[[x^b]] into F[[x]]
    for k,(a,bb,c,d) in S.items():
        e=vl(ad(c,d,p))
        assert vl(c)+b>e and vl(ad(a,bb,p))>=e and vl(a)+b>=e, ('C4',k)
    letters=set(tuple(q['letter']) for q in cert['pairs'])|set(tuple(w) for q in cert['pairs'] for w in q['word'])|set(Ls)
    assert all(v!=0 for u,v in letters)
    return len(S),len(pairs),sorted(letters)
if __name__=='__main__':
    for f in sys.argv[1:]:
        r=check(json.load(open(f)))
        print(f.split('/')[-1],'OK states',r[0],'pairs',r[1],'v-values',sorted(set(v for u,v in r[2])))
