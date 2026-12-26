"""Supplementary File S2.

Exact numbers a(n,2) and a(n,3) of leximin double occurrence words of size n
with pattern recurrence index two and three, for 3 <= n <= 16.

PI(w) <= k + 1 exactly when w arises from a word of index at most k by
inserting a repeat or return pattern of fresh symbols (reverse the first
reduction of an optimal sequence).  Words are stored as bytes in leximin form.
Run time about two minutes, memory about 3 GB.
"""
import sys
from fractions import Fraction


def canon(w):
    m = {}
    out = []
    for x in w:
        if x not in m:
            m[x] = len(m) + 1
        out.append(m[x])
    return bytes(out)


def inserts(u, k):
    L = len(u)
    al = bytes(range(200, 200 + k))
    ar = al[::-1]
    for i in range(L + 1):
        for j in range(i, L + 1):
            for b in (al, ar):
                yield canon(u[:i] + al + u[i:j] + b + u[j:])


def uniform(n):
    return {bytes(list(range(1, n + 1)) * 2),
            bytes(list(range(1, n + 1)) + list(range(n, 0, -1)))}


def P3(n):
    return Fraction((n - 3) * (121 * n**5 - 756 * n**4 + 667 * n**3
                               + 1196 * n**2 + 8092 * n - 18680), 120)


def main(N=16):
    S1 = {n: uniform(n) for n in range(1, N + 1)}
    S2 = {1: set()}
    for n in range(2, N + 1):
        s = set()
        for m in range(1, n):
            for u in S1[m]:
                s.update(inserts(u, n - m))
        S2[n] = s - S1[n]
    print('n  a(n,2)  (7n^3-18n^2-7n+30)/3  a(n,3)  sextic')
    for n in range(3, N + 1):
        s = set()
        for m in range(2, n):
            for u in S2[m]:
                s.update(inserts(u, n - m))
        s -= S2[n]
        s -= S1[n]
        f2 = Fraction(7 * n**3 - 18 * n**2 - 7 * n + 30, 3)
        print(n, len(S2[n]), f2, len(s), P3(n), flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 16)
