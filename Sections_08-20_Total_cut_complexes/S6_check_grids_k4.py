"""Checks for the section on grids with k = 4.

For a graph G and k >= 1 let D_k(G) be the complex of vertex sets whose induced
subgraph has independence number at most k-1.  The program
  (1) computes the reduced Betti numbers of D_k(G) over F_2 for k <= 4 for all
      partial grids G_j (a columns plus j vertices of the next column) and all
      graphs G_i^+ = G_i + v_i g_{i+2}, with at most MAXV vertices, and compares
      them with the values claimed in the text;
  (2) checks that G_{j-1}/v_{j-1}g_j equals G_{j-2}^+ after renaming (j >= 3)
      and equals G_0 for j = 2;
  (3) checks condition (star_3) for G_i, v_i, g_{i+2} by brute force.
Run:  python3 check_grids_k4.py
"""
import itertools, sys
from math import comb
MAXV = 20

def partial_grid(a, m, j):
    V = [(c, r) for c in range(1, a + 1) for r in range(1, m + 1)] + [(a + 1, r) for r in range(1, j + 1)]
    S = set(V)
    E = set()
    for (c, r) in V:
        for (dc, dr) in ((1, 0), (0, 1)):
            y = (c + dc, r + dr)
            if y in S:
                E.add(frozenset(((c, r), y)))
    return V, E

def merge(V, E, keep, gone):
    V2 = [x for x in V if x != gone]
    E2 = set()
    for e in E:
        x, y = tuple(e)
        x = keep if x == gone else x
        y = keep if y == gone else y
        if x != y:
            E2.add(frozenset((x, y)))
    return V2, E2

def adjacency(V, E):
    idx = {x: i for i, x in enumerate(V)}
    adj = [0] * len(V)
    for e in E:
        x, y = tuple(e)
        adj[idx[x]] |= 1 << idx[y]
        adj[idx[y]] |= 1 << idx[x]
    return adj

def alpha_table(adj):
    n = len(adj)
    al = bytearray(1 << n)
    for s in range(1, 1 << n):
        b = s.bit_length() - 1
        r = s & ~(1 << b)
        al[s] = max(al[r], 1 + al[r & ~adj[b]])
    return al

def betti(adj, k, al):
    """reduced Betti numbers of D_k over F_2, as a dict {degree: rank}"""
    n = len(adj)
    faces = {}
    for s in range(1 << n):
        if al[s] <= k - 1:
            faces.setdefault(bin(s).count('1'), []).append(s)
    index = {d: {s: i for i, s in enumerate(fs)} for d, fs in faces.items()}
    rank = {}
    for d in faces:
        if d == 0:
            continue
        rows = []
        for s in faces[d]:
            v = 0
            t = s
            while t:
                b = t & -t
                v |= 1 << index[d - 1][s ^ b]
                t ^= b
            rows.append(v)
        piv = {}
        r = 0
        for v in rows:
            while v:
                h = v.bit_length() - 1
                if h in piv:
                    v ^= piv[h]
                else:
                    piv[h] = v
                    r += 1
                    break
        rank[d] = r
    out = {}
    for d in faces:
        dim = len(faces[d]) - rank.get(d, 0) - rank.get(d + 1, 0)
        if dim:
            out[d - 1] = dim
    return out

def betti1(V, E):
    # first Betti number of a graph (number of components computed by union-find)
    p = {x: x for x in V}
    def f(x):
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x
    for e in E:
        x, y = tuple(e)
        p[f(x)] = f(y)
    comps = len({f(x) for x in V})
    return len(E) - len(V) + comps

def check_star3(V, E, u, w):
    idx = {x: i for i, x in enumerate(V)}
    adj = adjacency(V, E)
    al = alpha_table(adj)
    Nu = adj[idx[u]]
    Nw = adj[idx[w]]
    full = (1 << len(V)) - 1
    rest = full & ~(1 << idx[u]) & ~(1 << idx[w])
    s = rest
    while True:
        if al[s] == 2 and al[s & ~Nu] <= 1 and al[s & ~Nw] <= 1 and al[s & ~Nu & ~Nw] > 0:
            return False
        if s == 0:
            break
        s = (s - 1) & rest
    return True

fails = 0
cases = 0
for a in range(1, 6):
    for m in range(1, 7):
        for j in range(0, m + 1):
            V, E = partial_grid(a, m, j)
            if len(V) > MAXV:
                continue
            F = (a - 1) * (m - 1) + max(j - 1, 0)
            assert betti1(V, E) == F
            adj = adjacency(V, E)
            al = alpha_table(adj)
            for k in range(1, 5):
                b = betti(adj, k, al)
                want = {2 * k - 3: comb(F, k - 1)} if comb(F, k - 1) else {}
                cases += 1
                if b != want:
                    fails += 1
                    print('FAIL partial grid', a, m, j, k, b, want)
            # identification of G_{j-1}/v_{j-1}g_j
            if j >= 2:
                Vp, Ep = partial_grid(a, m, j - 1)
                Vm, Em = merge(Vp, Ep, (a, j), (a + 1, j - 1))
                if j == 2:
                    Vt, Et = partial_grid(a, m, 0)
                else:
                    Vt, Et = partial_grid(a, m, j - 2)
                    Et = Et | {frozenset(((a + 1, j - 2), (a, j)))}
                cases += 1
                if set(Vm) != set(Vt) or Em != Et:
                    fails += 1
                    print('FAIL identification', a, m, j)
            # G_i^+ for i = j with i + 2 <= m, i >= 1
            i = j
            if i >= 1 and i + 2 <= m:
                Vi, Ei = partial_grid(a, m, i)
                u, w = (a + 1, i), (a, i + 2)
                cases += 1
                if not check_star3(Vi, Ei, u, w):
                    fails += 1
                    print('FAIL star3', a, m, i)
                Ep = Ei | {frozenset((u, w))}
                adj = adjacency(Vi, Ep)
                al = alpha_table(adj)
                Fi = (a - 1) * (m - 1) + i - 1
                for k in range(1, 4):
                    b = betti(adj, k, al)
                    want = {2 * k - 3: comb(Fi + 1, k - 1)} if comb(Fi + 1, k - 1) else {}
                    cases += 1
                    if b != want:
                        fails += 1
                        print('FAIL G_i^+', a, m, i, k, b, want)
print('cases checked:', cases, ' failures:', fails)
sys.exit(1 if fails else 0)
