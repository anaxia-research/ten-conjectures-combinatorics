"""Supplementary File S3.

Pattern recurrence index of every leximin double occurrence word of size
n <= 7, computed directly from the definition (all repeat and return
reductions, no structural shortcut).  Reproduces the published table.
"""
from functools import lru_cache
from collections import Counter
import sys


def canon(w):
    m = {}
    out = []
    for x in w:
        if x not in m:
            m[x] = len(m) + 1
        out.append(m[x])
    return tuple(out)


def reductions(w):
    L = len(w)
    res = set()
    for a in range(L):
        for k in range(1, L // 2 + 1):
            if a + k > L:
                break
            al = w[a:a + k]
            if len(set(al)) < k:
                break
            for b in range(a + k, L - k + 1):
                be = w[b:b + k]
                if be == al or be == al[::-1]:
                    res.add(canon(w[:a] + w[a + k:b] + w[b + k:]))
    return res


@lru_cache(None)
def PI(w):
    if not w:
        return 0
    return 1 + min(PI(v) for v in reductions(w))


def leximin_dows(n):
    def rec(w, state, nxt):
        if len(w) == 2 * n:
            yield tuple(w)
            return
        opened = [x for x in range(1, nxt) if state[x] == 1]
        for x in opened:
            state[x] = 2
            w.append(x)
            yield from rec(w, state, nxt)
            w.pop()
            state[x] = 1
        if nxt <= n and 2 * n - len(w) >= len(opened) + 2:
            state[nxt] = 1
            w.append(nxt)
            yield from rec(w, state, nxt + 1)
            w.pop()
            state[nxt] = 0
    yield from rec([], [0] * (n + 2), 1)


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    for n in range(1, N + 1):
        C = Counter(PI(w) for w in leximin_dows(n))
        print(n, [C.get(r, 0) for r in range(1, n + 1)], flush=True)
