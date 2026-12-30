# Cohen-Macaulay test (Reisner's criterion over GF(2)) for the chains I_{n+r} of cycle edge ideals.
# I_{n+r} is the edge ideal of G on [1,m], m=n+r, with a~b iff |a-b|<=r+1 or |a-b|>=n-1.
# The Stanley-Reisner complex is the independence complex of G. The ring is Cohen-Macaulay over GF(2)
# iff for every face F the link of F has vanishing reduced homology below its top dimension.
import itertools, sys

def faces_of(m, adj):
    faces = [()]
    def ext(f, start):
        for v in range(start, m):
            if all(not adj[v][u] for u in f):
                g = f + (v,)
                faces.append(g)
                ext(g, v + 1)
    ext((), 0)
    return faces

def rank_gf2(rows):
    rows = [r for r in rows if r]
    rank = 0
    pivots = {}
    for r in rows:
        while r:
            h = r.bit_length() - 1
            if h in pivots:
                r ^= pivots[h]
            else:
                pivots[h] = r
                rank += 1
                break
    return rank

def reduced_betti(cx):
    # cx: list of faces (tuples), closed under subsets, containing ()
    by_dim = {}
    for f in cx:
        by_dim.setdefault(len(f) - 1, []).append(f)
    top = max(by_dim)
    index = {d: {f: i for i, f in enumerate(by_dim[d])} for d in by_dim}
    rk = {}
    for d in range(0, top + 1):
        rows = []
        for f in by_dim.get(d, []):
            v = 0
            for i in range(len(f)):
                g = f[:i] + f[i + 1:]
                v |= 1 << index[d - 1][g]
            rows.append(v)
        rk[d] = rank_gf2(rows)
    betti = {}
    for d in range(-1, top + 1):
        nd = len(by_dim.get(d, []))
        betti[d] = nd - rk.get(d, 0) - rk.get(d + 1, 0)
    return betti, top

def is_cm(m, adj):
    faces = faces_of(m, adj)
    fs = set(faces)
    dim = max(len(f) for f in faces) - 1
    for F in faces:
        link = [g for g in faces if not set(g) & set(F) and tuple(sorted(g + F)) in fs]
        b, top = reduced_betti(link)
        if any(len(g) - 1 != top for g in link if not any(set(g) < set(h) for h in link if len(h) == len(g) + 1)):
            return False  # not pure
        if any(b[d] for d in b if d < top):
            return False
    return True

def predicted(n, r):
    return r >= (n - 4) // 2 and r != n - 4

if __name__ == '__main__':
    bad = 0
    for n in range(6, 10):
        for r in range(0, n):
            m = n + r
            adj = [[(a != b) and (abs(a - b) <= r + 1 or abs(a - b) >= n - 1) for b in range(m)] for a in range(m)]
            cm = is_cm(m, adj)
            ok = (cm == predicted(n, r))
            bad += not ok
            print(f"n={n} r={r} m={m} Cohen-Macaulay={cm} predicted={predicted(n, r)} {'agree' if ok else 'DISAGREE'}")
    print("all agree" if bad == 0 else f"{bad} disagreements")
