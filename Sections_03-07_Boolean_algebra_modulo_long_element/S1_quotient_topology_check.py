#!/usr/bin/env python3
"""
Supplementary File S1.
Computer check of the homotopy types proved in the paper for the quotient
P_n = B_n / w_0 of the Boolean algebra by the long element w_0(i) = n+1-i.

For every n <= NMAX the program
  (a) builds P_n (orbits {A, w_0 A}, ordered by inclusion of representatives),
  (b) computes the reduced Betti numbers over GF(2) and GF(3) of the order
      complex of the proper part of P_n and compares them with those of
      S^{ceil(n/2)-2} * RP^{floor(n/2)-1}  (Theorem 1.4),
  (c) computes the reduced Betti numbers over GF(2) and GF(3) of every open
      interval (x, y) with rank difference r >= 2 and compares them with the
      four cases of Theorem 1.5:
        (i)   w_0 A not contained in B             : sphere S^{r-2}
        (ii)  w_0 A in B, A and B both invariant    : S^{ceil(r/2)-2} * RP^{floor(r/2)-1}
        (iii) w_0 A in B, exactly one invariant     : sphere S^{r-2}
        (iv)  w_0 A in B, neither invariant         : wedge of two spheres S^{r-2}
      (A in x and B in y are representatives with A contained in B),
  (d) reports whether every open interval has GF(3)-homology only in its top
      degree (the Cohen-Macaulay property over GF(3), Corollary 1.6).
The proofs in the paper do not use this program.
"""
import itertools, sys, time

def build(n):
    w0 = lambda A: frozenset(n + 1 - i for i in A)
    orb = {}
    for r in range(n + 1):
        for c in itertools.combinations(range(1, n + 1), r):
            A = frozenset(c)
            key = min(tuple(sorted(A)), tuple(sorted(w0(A))))
            orb.setdefault(key, (A, w0(A)))
    keys = sorted(orb, key=lambda k: (len(k), k))
    up = {i: [] for i in range(len(keys))}
    for i, k in enumerate(keys):
        for j, k2 in enumerate(keys):
            if len(k2) > len(k) and any(a <= b for a in orb[k] for b in orb[k2]):
                up[i].append(j)
    return keys, orb, up, w0

def chains_between(up, lo, hi_set):
    """all chains in the set S (given as membership test) """
    pass

def reduced_betti(simplices, p):
    from collections import defaultdict
    if not simplices:
        return {-1: 1}            # empty complex = S^{-1}
    bydim = defaultdict(list)
    for s in simplices:
        bydim[len(s) - 1].append(s)
    maxd = max(bydim)
    index = {d: {s: i for i, s in enumerate(bydim[d])} for d in bydim}
    def rank(d):
        piv = {}; rk = 0
        for s in bydim[d]:
            if d == 0:
                r = {0: 1}
            else:
                r = {}
                for i in range(len(s)):
                    r[index[d - 1][s[:i] + s[i + 1:]]] = (-1) ** i % p
            while r:
                c = min(r)
                if c in piv:
                    pr = piv[c]; f = r[c] * pow(pr[c], p - 2, p) % p
                    for cc, v in pr.items():
                        nv = (r.get(cc, 0) - f * v) % p
                        if nv: r[cc] = nv
                        else: r.pop(cc, None)
                else:
                    piv[c] = r; rk += 1; break
        return rk
    rk = {d: rank(d) for d in range(maxd + 1)}
    out = {}
    for d in range(maxd + 1):
        b = len(bydim[d]) - rk[d] - rk.get(d + 1, 0)
        if b: out[d] = b
    return out

def predicted_join(r, p):
    """reduced Betti numbers of S^{ceil(r/2)-2} * RP^{floor(r/2)-1} over GF(p)"""
    s = (r + 1) // 2 - 1          # join with S^{s-1} = s-fold suspension
    m = r // 2 - 1                # RP^m
    if m < 0:
        return {-1: 1} if s == 0 else {s - 1: 1}
    rp = {}
    if p == 2:
        for j in range(1, m + 1): rp[j] = 1
    else:
        if m % 2 == 1: rp[m] = 1
    return {j + s: v for j, v in rp.items()}

def open_interval_chains(up, x, y):
    els = [z for z in up[x] if y in up[z]]
    es = set(els); out = []
    def rec(ch):
        out.append(tuple(ch))
        for j in up[ch[-1]]:
            if j in es: rec(ch + [j])
    for e in els: rec([e])
    return out

def main(NMAX):
    allok = True
    for n in range(2, NMAX + 1):
        t0 = time.time()
        keys, orb, up, w0 = build(n)
        N = len(keys)
        bottom = 0; top = N - 1
        ninterv = 0; bad = 0; nonCM = 0
        cases = {}
        for x in range(N):
            for y in up[x]:
                A0, B0 = None, None
                for a in orb[keys[x]]:
                    for b in orb[keys[y]]:
                        if a <= b: A0, B0 = a, b
                A, B = A0, B0
                r = len(B) - len(A)
                if r < 2: continue
                ninterv += 1
                ch = open_interval_chains(up, x, y)
                inv = lambda S: w0(S) == S
                if not (w0(A) <= B):
                    case = 'i'; pred = {2: {r - 2: 1}, 3: {r - 2: 1}}
                elif inv(A) and inv(B):
                    case = 'ii'; pred = {2: predicted_join(r, 2), 3: predicted_join(r, 3)}
                elif inv(A) or inv(B):
                    case = 'iii'; pred = {2: {r - 2: 1}, 3: {r - 2: 1}}
                else:
                    case = 'iv'; pred = {2: {r - 2: 2}, 3: {r - 2: 2}}
                got = {p: reduced_betti(ch, p) for p in (2, 3)}
                if got != pred:
                    bad += 1; allok = False
                    print('  MISMATCH', n, keys[x], keys[y], case, got, pred)
                if any(d < r - 2 for d in got[3]): nonCM += 1
                cases[case] = cases.get(case, 0) + 1
                if x == bottom and y == top:
                    print(f'n={n}: whole proper part, GF(2) Betti {got[2]}, GF(3) Betti {got[3]}, '
                          f'predicted {pred[2]} / {pred[3]}')
        print(f'n={n}: {N} elements, {ninterv} intervals of length >= 2, cases {dict(sorted(cases.items()))}, '
              f'mismatches {bad}, intervals with GF(3)-homology below top {nonCM}  [{time.time()-t0:.1f}s]', flush=True)
    print('ALL CHECKS PASSED' if allok else 'SOME CHECK FAILED')

if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
