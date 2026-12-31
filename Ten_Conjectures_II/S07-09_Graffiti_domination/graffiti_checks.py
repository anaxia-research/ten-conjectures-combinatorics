"""Exhaustive checks for Sections 7-9 (Graffiti.pc conjectures 318, 397c, 392d, 436c and Lemma 8.4).
Requires nauty (geng, called as 'nauty-geng' or 'geng') and networkx.  Usage: python3 graffiti_checks.py"""
import itertools, shutil, subprocess, sys
import networkx as nx

GENG = shutil.which('nauty-geng') or shutil.which('geng')

def graphs(n, connected=True, extra=()):
    args = [GENG, '-q'] + (['-c'] if connected else []) + [str(n)] + list(extra)
    out = subprocess.run(args, capture_output=True, text=True).stdout.split()
    for s in out:
        yield nx.from_graph6_bytes(s.encode())

def adjmasks(G):
    n = G.number_of_nodes()
    return n, [sum(1 << u for u in G[v]) for v in range(n)]

def popc(x): return bin(x).count('1')

def gamma_k_sets(n, A, test):
    """least size of a set S (bitmask) with test(S) true"""
    for k in range(n + 1):
        for c in itertools.combinations(range(n), k):
            S = sum(1 << v for v in c)
            if test(S): return k
    return None

def is2dom(n, A, S):
    return all((S >> v) & 1 or popc(A[v] & S) >= 2 for v in range(n))

def isdom(n, A, S):
    return all((S >> v) & 1 or A[v] & S for v in range(n))

def mu(G, S=None):
    H = G if S is None else G.subgraph(S)
    return len(nx.max_weight_matching(H, maxcardinality=True))

# ---------- Conjecture 318 ----------
def dist_even_max(G):
    best = 0
    for v, d in nx.single_source_shortest_path_length(G, 0).items(): pass
    for v in G:
        dist = nx.single_source_shortest_path_length(G, v)
        best = max(best, sum(1 for x in dist.values() if x % 2 == 0))
    return best

def minimal_tds_sizes(n, A):
    full = (1 << n) - 1
    tds = [S for S in range(1, full + 1) if all(A[v] & S for v in range(n))]
    tset = set(tds)
    sizes = set()
    for S in tds:
        if all((S & ~(1 << v)) not in tset for v in range(n) if (S >> v) & 1):
            sizes.add(popc(S))
    return sizes

def check318(nmax):
    cnt = bad = 0
    for n in range(2, nmax + 1):
        mine = n * (n - 1) // 2 - n           # |E(Gbar)| <= n is necessary
        for G in graphs(n, True, ['%d:%d' % (max(mine, n - 1), n * (n - 1) // 2)]):
            ebar = n * (n - 1) // 2 - G.number_of_edges()
            if dist_even_max(G) < ebar: continue
            cnt += 1
            nn, A = adjmasks(G)
            if minimal_tds_sizes(nn, A) != {2}: bad += 1
    print('318: graphs satisfying the hypothesis, n<=%d: %d; minimal TDS of size other than 2: %d' % (nmax, cnt, bad))

# ---------- Conjectures 397c and 392d ----------
def check_g2(nmax):
    cnt = bad397 = bad392 = badstrong = 0
    for n in range(3, nmax + 1):
        for G in graphs(n):
            cnt += 1
            nn, A = adjmasks(G)
            deg = [popc(a) for a in A]
            P = [v for v in range(n) if deg[v] == 1]
            NP = set().union(*[set(G[v]) for v in P]) if P else set()
            NNP = set().union(*[set(G[v]) for v in NP]) if NP else set()
            g2 = gamma_k_sets(n, A, lambda S: is2dom(n, A, S))
            G2 = nx.power(G, 2); _, A2 = adjmasks(G2)
            gsq = gamma_k_sets(n, A2, lambda S: isdom(n, A2, S))
            if g2 > (n - len(NP)) + gsq: bad397 += 1
            dmin = min(deg); Ad = [v for v in range(n) if deg[v] == dmin]
            rest = [v for v in range(n) if v not in NNP]
            if g2 > mu(G) + mu(G, rest) + len(Ad): bad392 += 1
            if P:
                R = [v for v in range(n) if v not in P and v not in NP]
                R2 = [v for v in R if v not in NNP]
                if g2 > len(P) + mu(G) + mu(G, R2): badstrong += 1
    print('397c/392d: connected graphs 3<=n<=%d: %d; violations 397c %d, 392d %d, stronger form of Thm 8.5 %d'
          % (nmax, cnt, bad397, bad392, badstrong))

def check_lemmaL(nmax):
    cnt = bad = 0
    for n in range(1, nmax + 1):
        for G in graphs(n, False):
            V = list(G); deg = dict(G.degree()); nn, A = adjmasks(G)
            muH = mu(G)
            for f in itertools.product(*[range(min(2, deg[v]) + 1) for v in V]):
                cnt += 1
                F2 = [v for v in V if f[v] == 2]
                bound = muH + mu(G, F2)
                ok = False
                for k in range(bound + 1):
                    for c in itertools.combinations(V, k):
                        Y = sum(1 << v for v in c)
                        if all((Y >> v) & 1 or popc(A[v] & Y) >= f[v] for v in V):
                            ok = True; break
                    if ok: break
                if not ok: bad += 1
    print('Lemma 8.4: graphs on at most %d vertices with all admissible f: %d cases, failures %d' % (nmax, cnt, bad))

# ---------- Conjecture 436c ----------
def hh_k(deg):
    d = sorted(deg, reverse=True); k = 0
    while 0 not in d:
        k += 1; a = d.pop(0)
        for i in range(a): d[i] -= 1
        d.sort(reverse=True)
    return k

def wp(deg):
    d = sorted(deg); n = len(d)
    return max(j for j in range(1, n + 1) if j + d[j - 1] <= n)

def alpha2(n, A):
    best = 0
    for S in range(1 << n):
        if popc(S) > best and all(popc(A[v] & S) <= 1 for v in range(n) if (S >> v) & 1):
            best = popc(S)
    return best

def check436(nfull, nres):
    cnt = bad = res = badres = 0
    for n in range(4, nres + 1):
        for G in graphs(n):
            nn, A = adjmasks(G); deg = [popc(a) for a in A]
            D = [v for v in range(n) if any(u != v and (A[u] | 1 << u) & ~(A[v] | 1 << v) == 0 for u in range(n))]
            Dm = max([popc(A[v] & sum(1 << u for u in D)) for v in D], default=0)
            k = hh_k(deg)
            residual = (k == 1 and Dm == 0)
            if n > nfull and not residual: continue
            a2 = alpha2(n, A); W = wp(deg)
            if n <= nfull:
                cnt += 1
                if a2 > k * W + Dm: bad += 1
            if residual:
                res += 1
                if a2 > W: badres += 1
    print('436c: connected graphs 4<=n<=%d: %d, violations %d; residual class (k=1, D independent) n<=%d: %d graphs, violations %d'
          % (nfull, cnt, bad, nres, res, badres))

if __name__ == '__main__':
    check318(9)
    check_g2(8)
    check_lemmaL(6)
    check436(8, 9)
