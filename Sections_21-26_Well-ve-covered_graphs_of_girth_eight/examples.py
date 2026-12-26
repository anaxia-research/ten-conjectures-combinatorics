"""Brute-force checks (pure Python) of the small examples in the paper.

For a graph G it lists the sizes of all minimal ve-dominating sets
(independent ones and all ones).  A set S ve-dominates edge ab if S meets
N[a] u N[b]; S is minimal iff every s in S has a private edge.
"""
def sizes(n, edges, indep_only):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v); adj[v].add(u)
    cl = [adj[i] | {i} for i in range(n)]
    cov = [cl[u] | cl[v] for u, v in edges]
    out = {}
    for mask in range(1 << n):
        S = {i for i in range(n) if mask >> i & 1}
        if indep_only and any(adj[i] & S for i in S):
            continue
        if not all(c & S for c in cov):
            continue
        if all(any(c & S == {s} for c in cov) for s in S):
            out[len(S)] = out.get(len(S), 0) + 1
    return out

def cycle(n):
    return [(i, (i + 1) % n) for i in range(n)]

if __name__ == "__main__":
    for n in range(3, 16):
        s = sizes(n, cycle(n), True)
        print(f"C_{n}: independent minimal ve-dominating set sizes {s}",
              "well-ve-covered" if len(s) == 1 else "")
    # Remark 6.2: K4 on {10,11,12,13} with threads 10-11 (length 5),
    # 12-13 (length 3) and length 2 on the other four edges.
    H = [(0,7),(0,9),(1,8),(1,12),(2,9),(2,10),(3,10),(3,12),(4,10),(4,13),
         (5,11),(5,12),(6,11),(6,13),(7,11),(8,13)]
    print("H independent:", sizes(14, H, True))
    print("H all minimal ve-dominating sets:", sizes(14, H, False))
