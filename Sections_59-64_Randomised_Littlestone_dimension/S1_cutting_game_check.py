"""Supplementary File S1.

(a) Solves the discounted cutting game exactly, in rational arithmetic, for
    every multiset of pieces of total measure at most N, and compares the
    value with the greedy value G(S) = sum_i 2^{-i} lam(q_i), where q_1 >= q_2
    >= ... are the internal node sizes of the greedy trees of all pieces.
(b) Checks the key inequality M_c(u)+M_c(v) >= M_c(u*)+M_c(v*) at every
    breakpoint c, for every piece p <= P and every cut p = u+v.
Usage: python3 S1_cutting_game_check.py [N] [P]
"""
import sys
from fractions import Fraction as Fr
from functools import lru_cache


def lam(x):
    t = x.bit_length() - 1
    return t + Fr(x - (1 << t), 1 << t)


def greedy_split(x):
    t = x.bit_length() - 1
    u = max(1 << (t - 1), x - (1 << t))
    return u, x - u


@lru_cache(None)
def Q(x):
    """Internal node sizes of the greedy tree of a piece x (empty for x=1)."""
    if x <= 1:
        return ()
    u, v = greedy_split(x)
    return (x,) + Q(u) + Q(v)


def F(values):
    vals = sorted(values, reverse=True)
    return sum(Fr(1, 2 ** (i + 1)) * a for i, a in enumerate(vals))


def G(S):
    return F([lam(y) for p in S for y in Q(p)])


@lru_cache(None)
def V(S):
    best = Fr(0)
    S = list(S)
    for idx, p in enumerate(S):
        if idx > 0 and S[idx - 1] == p:
            continue
        for u in range(1, p // 2 + 1):
            v = p - u
            rest = tuple(sorted(S[:idx] + S[idx + 1:] + [u, v]))
            val = Fr(1, 2) * (1 + Fr(1, 2) * (lam(u) + lam(v)) + V(rest))
            best = max(best, val)
    return best


def partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def check_key_inequality(P):
    """Exact check of M_c(u)+M_c(v) >= M_c(u*)+M_c(v*) for all p <= P, all cuts
    p = u+v and every breakpoint c (every value lam(y), 1 <= y <= P, and one c
    above all of them).  Both sides are piecewise linear in c with breakpoints
    among these values, so checking them covers every real c.  Values of lam
    are scaled by 2^K to exact integers."""
    import numpy as np
    from bisect import bisect_left
    K = P.bit_length()
    def lam_int(y):
        t = y.bit_length() - 1
        return t * (1 << K) + (y - (1 << t)) * (1 << (K - t))
    cs = sorted({lam_int(y) for y in range(1, P + 1)} | {(K + 2) << K})
    cs_arr = np.array(cs, dtype=np.int64)
    Mtab = [None] * (P + 1)
    for x in range(1, P + 1):
        vals = sorted(lam_int(y) for y in Q(x))
        pref = [0]
        for a in vals:
            pref.append(pref[-1] + a)
        row = np.empty(len(cs), dtype=np.int64)
        for i, c in enumerate(cs):
            j = bisect_left(vals, c)  # vals[:j] < c <= vals[j:]
            row[i] = pref[j] + c * (len(vals) - j)
        Mtab[x] = row
    viol = 0
    checks = 0
    for p in range(2, P + 1):
        us, vs = greedy_split(p)
        base = Mtab[us] + Mtab[vs]
        for u in range(1, p // 2 + 1):
            d = Mtab[u] + Mtab[p - u] - base
            checks += len(cs)
            viol += int((d < 0).sum())
    return checks, viol


def main(N=20, P=400):
    count = 0
    for n in range(1, N + 1):
        for S in partitions(n):
            S = tuple(sorted(S))
            assert V(S) == G(S), S
            count += 1
    print(f'(a) game value equals greedy value for all {count} multisets of total measure <= {N}')
    checks, viol = check_key_inequality(P)
    print(f'(b) key inequality: {checks} checks for p <= {P}, violations: {viol}')
    print('R(m+1) for m = 0..10:', [str(G((m + 1,))) for m in range(11)])


if __name__ == '__main__':
    args = [int(a) for a in sys.argv[1:]]
    main(*args)
