"""Supplementary File S1.

Enumerates all reduced typed skeletons with at most five strand pairs,
keeps those of pattern recurrence index two, prints them, tabulates the
numbers c(h,a,b), and evaluates the resulting counting formula.

A double occurrence word (DOW) is stored as a tuple of positive integers
in first-occurrence (leximin) form.  Types of a strand pair:
  H  hairpin   (block x1...xr xr...x1, r >= 1)
  1  ordinary pair of length 1
  X  ordinary pair of length >= 2, parallel   (repeat)
  N  ordinary pair of length >= 2, antiparallel (return)
"""
import itertools
from math import comb
from fractions import Fraction


def canon(w):
    m = {}
    out = []
    for x in w:
        if x not in m:
            m[x] = len(m) + 1
        out.append(m[x])
    return tuple(out)


def reductions(w):
    """All words obtained from w by one repeat or return reduction."""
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


def is_uniform(w):
    n = len(w) // 2
    return w == tuple(range(1, n + 1)) * 2 or \
        w == tuple(range(1, n + 1)) + tuple(range(n, 0, -1))


def index_at_most_two(w):
    """Returns 1 or 2 if PI(w) equals that value, and 3 if PI(w) >= 3."""
    if is_uniform(w):
        return 1
    return 2 if any(is_uniform(v) for v in reductions(w)) else 3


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


def mates(w):
    pos = {}
    mt = [0] * len(w)
    for i, x in enumerate(w):
        if x in pos:
            mt[i] = pos[x]
            mt[pos[x]] = i
        else:
            pos[x] = i
    return mt


def strand_pairs(w):
    """Number of strand pairs of w (a hairpin counts once)."""
    mt = mates(w)
    L = len(w)
    cuts = [0] + [p + 1 for p in range(L - 1) if abs(mt[p + 1] - mt[p]) != 1] + [L]
    strands = [(cuts[i], cuts[i + 1]) for i in range(len(cuts) - 1)]
    hair = sum(1 for (a, b) in strands if a <= mt[a] < b)
    return (len(strands) + hair) // 2


def realize(sk, types):
    """Word with skeleton sk, types as given, every length 1 or 2."""
    word, occ, nid = [], {}, [0]

    def new():
        nid[0] += 1
        return nid[0]
    for x in sk:
        t = types[x]
        if t == 'H':
            if x in occ:
                continue
            occ[x] = 1
            word += [new()] * 2
        elif t == '1':
            if x not in occ:
                occ[x] = [new()]
            word += occ[x]
        else:
            if x not in occ:
                occ[x] = [new(), new()]
                word += occ[x]
            else:
                word += occ[x] if t == 'X' else occ[x][::-1]
    return canon(word)


def main(smax=5):
    classes = {}
    by_s = {}
    listing = []
    for s in range(1, smax + 1):
        count = 0
        for sk in leximin_dows(s):
            first, second = {}, {}
            for i, x in enumerate(sk):
                (second if x in first else first)[x] = i
            opts = [['H', 'X'] if second[x] == first[x] + 1 else ['1', 'X', 'N']
                    for x in range(1, s + 1)]
            for tp in itertools.product(*opts):
                types = dict(zip(range(1, s + 1), tp))
                w = realize(sk, types)
                if strand_pairs(w) != s:
                    continue          # not reduced
                if index_at_most_two(w) != 2:
                    continue
                h = tp.count('H')
                a = tp.count('1')
                b = tp.count('X') + tp.count('N')
                classes[(h, a, b)] = classes.get((h, a, b), 0) + 1
                count += 1
                listing.append((s, ''.join(map(str, sk)), ''.join(tp), h, a, b))
        by_s[s] = count
    print('Reduced typed skeletons of index two, by number of strand pairs:', by_s)
    print('Total:', sum(by_s.values()))
    print('c(h,a,b):')
    for key in sorted(classes):
        print('  ', key, classes[key])

    def a2(n):
        tot = 0
        for (h, a, b), c in classes.items():
            if h + b == 0:
                tot += c if n == a else 0
            elif n - a - b - 1 >= 0:
                tot += c * comb(n - a - b - 1, h + b - 1)
        return tot
    print('n, count from skeletons, (7n^3-18n^2-7n+30)/3')
    for n in range(1, 41):
        f = Fraction(7 * n ** 3 - 18 * n ** 2 - 7 * n + 30, 3)
        print(n, a2(n), f, 'OK' if n < 3 or a2(n) == f else 'MISMATCH')
    print('\nList (s, skeleton, types per letter, h, a, b):')
    for row in listing:
        print(*row)


if __name__ == '__main__':
    main()
