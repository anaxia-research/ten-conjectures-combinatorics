import sys, itertools, networkx as nx
from fractions import Fraction
from functools import lru_cache
import sympy
from math import factorial
# tangent numbers T_N: tan x = sum T_N x^N/N!
def tangent_numbers(N):
    x=sympy.symbols('x')
    s=sympy.series(sympy.tan(x),x,0,N+2).removeO()
    return {k: sympy.Rational(s.coeff(x,k))*factorial(k) for k in range(1,N+1)}
TN=tangent_numbers(41)
def f(k): # even k: E[Re gain] = T_{k-1}/(k-1)!
    return Fraction(int(TN[k-1]), factorial(k-1))
def padd(a,b):
    n=max(len(a),len(b)); r=[Fraction(0)]*n
    for i,c in enumerate(a): r[i]+=c
    for i,c in enumerate(b): r[i]+=c
    return r
def pscale(a,c): return [c*x for x in a]
def pshift(a): return [Fraction(0)]+a  # multiply by x (coeff list low->high)
def abar(G):
    nodes=list(G.nodes()); idx={v:i for i,v in enumerate(nodes)}
    n=len(nodes); adj=[0]*n
    for u,v in G.edges(): adj[idx[u]]|=1<<idx[v]; adj[idx[v]]|=1<<idx[u]
    @lru_cache(maxsize=None)
    def A(mask):
        if mask==0: return (Fraction(1),)
        v=(mask & -mask).bit_length()-1
        rest=mask & ~(1<<v)
        res=pshift(list(A(rest)))
        nb=adj[v]&rest
        u_=nb
        while u_:
            u=(u_&-u_).bit_length()-1; u_&=u_-1
            res=padd(res,pscale(list(A(rest&~(1<<u))),Fraction(-1)))
        # even cycles through v within mask: enumerate paths from v
        # cycles v - a ... b - v, count each cycle once: require a<b (first and last neighbor)
        def dfs(path_end, visited, length, first):
            nonlocal res
            nbrs=adj[path_end]&mask&~visited
            # close cycle
            if length>=3 and (adj[path_end]>>v)&1 and (length+1)%2==0 and path_end>first:
                pass
            w_=nbrs
            while w_:
                w=(w_&-w_).bit_length()-1; w_&=w_-1
                dfs_inner(w, visited|(1<<w), length+1, first)
        def dfs_inner(cur, visited, nverts, first):
            nonlocal res
            # path v=first? we track: path from v through ... to cur, nverts = number of vertices on path incl v
            if nverts>=4 and nverts%2==0 and (adj[cur]>>v)&1 and cur>first:
                k=nverts
                res=padd(res,pscale(list(A(mask&~visited)),Fraction(-2)*f(k)))
            w_=adj[cur]&mask&~visited
            while w_:
                w=(w_&-w_).bit_length()-1; w_&=w_-1
                dfs_inner(w, visited|(1<<w), nverts+1, first)
        nb2=adj[v]&mask
        a_=nb2
        while a_:
            a=(a_&-a_).bit_length()-1; a_&=a_-1
            # path v,a,...; first neighbor a; closing neighbor must be > a to count once
            def go(cur, visited, nverts):
                nonlocal res
                if nverts>=4 and nverts%2==0 and cur!=a and (adj[cur]>>v)&1 and cur>a:
                    res=padd(res,pscale(list(A(mask&~visited)),Fraction(-2)*f(nverts)))
                w_=adj[cur]&mask&~visited
                while w_:
                    w=(w_&-w_).bit_length()-1; w_&=w_-1
                    go(w, visited|(1<<w), nverts+1)
            go(a, (1<<v)|(1<<a), 2)
        return tuple(res)
    return list(A((1<<n)-1))
def realrooted_exact(coeffs):
    x=sympy.symbols('x')
    p=sum(sympy.Rational(c.numerator,c.denominator)*x**i for i,c in enumerate(coeffs))
    p=sympy.Poly(p,x)
    deg=p.degree()
    nreal=sum(m for r,m in p.intervals()) if False else len(sympy.real_roots(p))
    return nreal==deg, nreal, deg
if __name__=='__main__':
    for line in sys.stdin:
        G=nx.from_graph6_bytes(line.strip().encode())
        c=abar(G); ok,nr,d=realrooted_exact(c)
        if not ok: print('NONREAL',line.strip(),nr,d,flush=True)
    print('done')
