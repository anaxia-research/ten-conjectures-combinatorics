#!/usr/bin/env python3
"""Supplementary File S1.

Computer checks for the paper "Homotopy Types of Total Cut Complexes of
Cycles and Trees of Cliques".

For a graph G and k >= 1 let D_k(G) be the complex of vertex sets sigma with
alpha(G[sigma]) <= k-1 (the Alexander dual of the total k-cut complex).
The program
  (1) computes discrete Morse critical cells of D_k(G) for an element
      matching (vertices processed in a fixed order); when all critical
      cells lie in one dimension d, D_k(G) is a wedge of d-spheres;
  (2) computes reduced Betti numbers over GF(2);
  (3) checks the statements of the paper on the graphs listed below.
Run:  python3 S1_total_cut_checks.py      (a few minutes on one core)
"""
import random, sys
from math import comb
from collections import Counter
sys.setrecursionlimit(10000)

class Graph:
    def __init__(self):
        self.V = []; self.idx = {}; self.adj = []
    def vert(self, x):
        if x not in self.idx:
            self.idx[x] = len(self.V); self.V.append(x); self.adj.append(0)
        return self.idx[x]
    def edge(self, x, y):
        a = self.vert(x); b = self.vert(y)
        if a != b:
            self.adj[a] |= 1 << b; self.adj[b] |= 1 << a

def has_indep(mask, need, adj):
    """True if the vertex set `mask` contains an independent set of size `need`."""
    if need <= 0: return True
    if bin(mask).count('1') < need: return False
    v = (mask & -mask).bit_length() - 1
    if has_indep(mask & ~adj[v] & ~(1 << v), need - 1, adj): return True
    return has_indep(mask & ~(1 << v), need, adj)

def complex_from(N, cond):
    """All faces (bitmasks) of the hereditary family {s : cond(s)}, by size."""
    faces = [[0]]; level = [0]
    while True:
        nxt = set()
        for f in level:
            for v in range(f.bit_length(), N):
                g = f | (1 << v)
                if cond(g): nxt.add(g)
        if not nxt: break
        level = sorted(nxt); faces.append(level)
    return faces

def Dk(G, k, adj=None):
    adj = G.adj if adj is None else adj
    return complex_from(len(G.V), lambda s: not has_indep(s, k, adj))

def morse(faces, N):
    """Element matching; returns {dimension: number of critical cells} (empty face has dim -1)."""
    S = set(f for L in faces for f in L)
    for v in range(N):
        b = 1 << v
        for s in [s for s in S if not s & b and (s | b) in S]:
            S.discard(s); S.discard(s | b)
    return dict(Counter(bin(s).count('1') - 1 for s in S))

def rank2(rows):
    piv = {}; r = 0
    for x in rows:
        while x:
            h = x.bit_length() - 1
            if h in piv: x ^= piv[h]
            else: piv[h] = x; r += 1; break
    return r

def betti2(faces):
    """Reduced Betti numbers over GF(2): {dimension: rank}."""
    index = [{f: i for i, f in enumerate(L)} for L in faces]
    ranks = [0] * (len(faces) + 1)
    for d in range(1, len(faces)):
        rows = []
        for f in faces[d]:
            row = 0; g = f
            while g:
                b = g & -g; g ^= b; row |= 1 << index[d - 1][f ^ b]
            rows.append(row)
        ranks[d] = rank2(rows)
    out = {}
    for d in range(len(faces)):
        b = len(faces[d]) - ranks[d] - (ranks[d + 1] if d + 1 < len(faces) else 0)
        if b: out[d - 1] = b
    return out

# ---------------------------------------------------------------- graphs
def path_cliques(N, m, name=lambda i, c: (i, c), first=0):
    G = Graph()
    for i in range(first, first + N):
        for a in range(m): G.vert(name(i, a))
    for i in range(first, first + N):
        for a in range(m):
            for b in range(a + 1, m): G.edge(name(i, a), name(i, b))
            if i + 1 < first + N: G.edge(name(i, a), name(i + 1, a))
    return G

def tree_cliques(n, m, tree_edges):
    G = Graph()
    for i in range(n):
        for a in range(m): G.vert((i, a))
    for i in range(n):
        for a in range(m):
            for b in range(a + 1, m): G.edge((i, a), (i, b))
    for (i, j) in tree_edges:
        for a in range(m): G.edge((i, a), (j, a))
    return G

def cycle_cliques(n, m, pi=None):
    pi = pi or tuple(range(m))
    G = path_cliques(n, m)
    for c in range(m): G.edge((n - 1, pi[c]), (0, c))
    return G

def lam(N, k, m): return sum(comb(N - 1, i) * (m - 1) ** i for i in range(k))
def b_tree(n, k, m): return comb(n - 1, k - 1) * (m - 1) ** (k - 1)
def b_cyc(n, k, m): return sum(comb(n, i) * (m - 1) ** i for i in range(k))

def wedge(res, d, b):
    return res == ({d: b} if b else {})

ALL_OK = True
def report(name, ok, extra=''):
    global ALL_OK
    ALL_OK &= ok
    print(('OK  ' if ok else 'FAIL') + '  ' + name + ('  ' + extra if extra else ''), flush=True)

def main():
    random.seed(2026)
    print('== Theorem 1.1: trees of cliques (random trees) ==')
    for trial in range(20):
        n = random.choice([4, 5, 6, 7]); m = random.choice([2, 3, 4]); k = random.choice([1, 2, 3, 4])
        if n * m > 24: m = 3
        E = [(i, random.randrange(i)) for i in range(1, n)]
        G = tree_cliques(n, m, E); r = morse(Dk(G, k), len(G.V))
        report(f'tree {E} m={m} k={k}', wedge(r, 2 * k - 3, b_tree(n, k, m)), f'critical {r}, predicted {b_tree(n,k,m)} x S^{2*k-3}')

    print('== Propositions 5.2 and 5.3: seam edge and identified ends ==')
    for (N, k, m) in [(4, 2, 3), (6, 3, 3), (7, 3, 3), (8, 3, 3), (7, 3, 4), (8, 4, 3)]:
        for (a, b) in [(0, 0), (0, 1)]:
            G = path_cliques(N, m); G.edge((N - 1, a), (0, b))
            r = morse(Dk(G, k), len(G.V))
            report(f'Pi_{N}({a},{b}) m={m} k={k}', wedge(r, 2 * k - 3, lam(N, k, m)), f'critical {r}, predicted {lam(N,k,m)}')
            if N >= 2 * k + 1:
                nm = lambda i, c, a=a, b=b, N=N: 'w' if (i, c) in [(N - 1, a), (0, b)] else (i, c)
                H = path_cliques(N, m, nm); r = morse(Dk(H, k), len(H.V))
                report(f'Lambda_{N}({a},{b}) m={m} k={k}', wedge(r, 2 * k - 3, lam(N, k, m)), f'critical {r}, predicted {lam(N,k,m)}')

    print('== Lemma 5.1: condition (*) for the seam edge ==')
    for (N, k, m) in [(6, 3, 3), (7, 3, 3), (8, 4, 3)]:
        G = path_cliques(N, m); n_all = len(G.V)
        u = 1 << G.idx[(N - 1, 0)]; v = 1 << G.idx[(0, 1)]
        Nu = G.adj[G.idx[(N - 1, 0)]]; Nv = G.adj[G.idx[(0, 1)]]
        rest = ((1 << n_all) - 1) & ~u & ~v
        al = lambda s, t: not has_indep(s, t + 1, G.adj)
        bad = 0; cnt = 0
        for L in complex_from(n_all, lambda s: (s & ~rest) == 0 and al(s, k - 1)):
            for s in L:
                if has_indep(s, k - 1, G.adj) and al(s & ~Nu, k - 2) and al(s & ~Nv, k - 2):
                    cnt += 1
                    if not al(s & ~Nu & ~Nv, k - 3): bad += 1
        report(f'(*) on P_{N} x K_{m}, k={k}', bad == 0, f'{cnt} sets tested, {bad} violations')

    print('== Lemma 6.1: pairwise pieces B_cd = E_cd u E_dc, E_cd n E_dc = Y ==')
    for (n, k, m) in [(6, 3, 3), (7, 3, 3), (7, 3, 4), (8, 4, 3)]:
        H = path_cliques(n - 1, m, first=1); N = len(H.V); adj = H.adj
        p = [1 << H.idx[(n - 1, a)] for a in range(m)]; q = [1 << H.idx[(1, a)] for a in range(m)]
        al = lambda s, t, A=adj: not has_indep(s, t + 1, A)
        def plus(x, y):
            A = list(adj); i = x.bit_length() - 1; j = y.bit_length() - 1
            A[i] |= y; A[j] |= x; return A
        c, d = 0, 1
        A1 = plus(p[c], q[d]); A2 = plus(p[d], q[c])
        B = set(f for L in complex_from(N, lambda s: al(s, k - 1) and al(s & ~p[c] & ~q[c], k - 2) and al(s & ~p[d] & ~q[d], k - 2)) for f in L)
        E1 = set(f for L in complex_from(N, lambda s: al(s, k - 2, A1)) for f in L)
        E2 = set(f for L in complex_from(N, lambda s: al(s, k - 2, A2)) for f in L)
        Y = set(f for L in complex_from(N, lambda s: al(s, k - 2)) for f in L)
        report(f'n={n} m={m} k={k}', B == (E1 | E2) and (E1 & E2) == Y, f'|B_cd|={len(B)}')

    print('== Theorem 1.2: cycles of cliques, n >= 2k (untwisted and twisted) ==')
    for (n, m, k, pi) in [(4, 3, 2, None), (6, 3, 2, None), (6, 3, 3, None), (7, 3, 3, None), (8, 3, 3, None),
                          (9, 3, 3, None), (6, 4, 3, None), (7, 4, 3, None), (8, 5, 3, None), (8, 3, 4, None),
                          (6, 3, 3, (1, 2, 0)), (7, 3, 3, (1, 0, 2)), (6, 4, 3, (1, 0, 3, 2)), (8, 3, 4, (1, 2, 0)),
                          (6, 2, 3, None), (6, 2, 3, (1, 0))]:
        G = cycle_cliques(n, m, pi); r = morse(Dk(G, k), len(G.V))
        report(f'C_{n} x K_{m} twist={pi} k={k}', wedge(r, 2 * k - 3, b_cyc(n, k, m)), f'critical {r}, predicted {b_cyc(n,k,m)}')

    print('== Cross-check: total cut complexes computed directly (GF(2) Betti numbers) ==')
    for (kind, n, m, k) in [('C', 5, 2, 2), ('C', 6, 2, 3), ('C', 4, 3, 2), ('P', 4, 3, 3), ('P', 5, 2, 3)]:
        G = cycle_cliques(n, m) if kind == 'C' else path_cliques(n, m)
        N = len(G.V); full = (1 << N) - 1
        tot = complex_from(N, lambda s: has_indep(full & ~s, k, G.adj))
        bt = betti2(tot)
        pred = b_cyc(n, k, m) if kind == 'C' else b_tree(n, k, m)
        report(f'Tot_{k}({kind}_{n} x K_{m})', bt == {m * n - 2 * k: pred}, f'Betti {bt}, predicted {pred} in degree {m*n-2*k}')

    print('== Computed values below the range n >= 2k (untwisted cycles; data only) ==')
    for (n, m, k) in [(4, 3, 3), (5, 3, 3), (4, 4, 3), (5, 4, 3), (5, 5, 3), (6, 3, 4), (7, 3, 4)]:
        G = cycle_cliques(n, m); r = morse(Dk(G, k), len(G.V))
        print(f'      C_{n} x K_{m}, k={k}: critical cells {r}; sum_(i<k) C(n,i)(m-1)^i = {b_cyc(n,k,m)}', flush=True)

    print('ALL CHECKS PASSED' if ALL_OK else 'SOME CHECK FAILED')

if __name__ == '__main__':
    main()
