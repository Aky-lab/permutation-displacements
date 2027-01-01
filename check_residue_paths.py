"""Independent checks for the residue criterion and its integral lifts."""
from collections import Counter
from itertools import permutations, product
from math import gcd
from random import Random

from residue_paths import (expand, paths_for_support, plan, replay, trim,
                           endpoints)


def witness(q, stock):
    """Tiny brute-force test in the exclusion process, ignoring time."""
    Q = len(stock) - 1
    N = sum(stock)
    S = frozenset(range(q))
    T = frozenset((i + N) % Q for i in S)
    todo = [(S, tuple(stock))]
    seen = set()
    while todo:
        s, c = todo.pop()
        if s == T:
            return True
        if (s, c) in seen:
            continue
        seen.add((s, c))
        for a in s:
            for r in range(1, Q):
                b = (a + r) % Q
                if b not in s and c[r]:
                    todo.append((s - {a} | {b}, c[:r] + (c[r] - 1,) + c[r+1:]))
    return False


def simple_paths(q, stock):
    Q = len(stock) - 1
    start, finish = endpoints(q, Q, sum(stock))

    def search(i, ends, p, left):
        x = p[-1]
        if x in ends:
            if i + 1 == len(start):
                return [p]
            tail = search(i + 1, ends - {x}, (start[i+1],), left)
            if tail is not None:
                return [p] + tail
        for r in range(1, Q):
            y = (x + r) % Q
            if left[r] and y not in p:
                ans = search(i, ends, p + (y,), left[:r] + [left[r] - 1] + left[r+1:])
                if ans is not None:
                    return ans
        return None

    return search(0, set(finish), (start[0],), list(stock)) if start else []


def positive(q, stock, paths=None, small=False):
    words = plan(q, stock, paths)
    replay(q, stock, words)
    if small:
        perm = [i + r - q for i, r in enumerate(expand(words))]
        assert sorted(perm) == list(range(sum(stock)))
        assert Counter(x - i + q for i, x in enumerate(perm)) == Counter(
            {r: a for r, a in enumerate(stock) if a})


def brute():
    total = 0
    for N in range(2, 9):
        for p in permutations(range(N)):
            d = [x - i for i, x in enumerate(p)]
            q, Q = -min(d), max(d) - min(d)
            if not q:
                continue
            # A permutation gives a literal path through the residue states.
            S = set(range(q))
            for i, a in enumerate(d):
                r = q + a
                if r:
                    S.remove(i % Q)
                    assert (i + r) % Q not in S
                    S.add((i + r) % Q)
                else:
                    assert i % Q not in S
            assert S == {(i + N) % Q for i in range(q)}
            total += 1
    print("permutations", total)


def tiny():
    counts = Counter()
    for Q in range(2, 7):
        for q in range(1, Q):
            for inner in product(range(3), repeat=Q-1):
                for a, b in product(range(1, 5), repeat=2):
                    s = [a, *inner, b]
                    if sum((r - q) * c for r, c in enumerate(s)):
                        continue
                    paths = simple_paths(q, s)
                    assert (paths is not None) == witness(q, s)
                    if paths is None:
                        counts['fail'] += 1
                    else:
                        counts['pass'] += 1
                        s[0] += (2 * Q**2 + q*(Q-q)) * (Q - q)
                        s[Q] += (2 * Q**2 + q*(Q-q)) * q
                        positive(q, s, paths, small=True)
    print("path tests", dict(counts))


def many():
    rng = Random(4965)
    counts = Counter()
    for Q in range(2, 46):
        for q in range(1, Q):
            d = rng.choice([d for d in range(1, Q+1) if Q % d == 0])
            c = [0] * (Q + 1)
            c[0] = (2 * Q**2 + q*(Q-q)) * (Q - q)
            c[Q] = (2 * Q**2 + q*(Q-q)) * q
            for i in range(d, Q, d):
                if i != d and rng.randrange(3) == 1:
                    continue
                c[i] = q*(Q-q) + rng.randrange(Q**2)
                if Q % 3:
                    c[i] += rng.randrange(10**60)
            # Balance by adding whole stocks, then adjust the extremes.
            g = gcd(q, Q)
            k = sum((r - q) * z for r, z in enumerate(c))
            if k % g:
                c[d] += next(t for t in range(1, g+1) if (k + d*t) % g == 0)
            k = sum((r - q) * z for r, z in enumerate(c))
            a = max(k//q + 1, 0)
            while (a*q - k) % (Q - q):
                a += 1
            c[0] += a
            c[Q] += (a*q-k)//(Q-q)
            if q % d and sum(c) % d:
                try:
                    paths_for_support(q, c)
                except ValueError:
                    counts['fail'] += 1
                    continue
                raise AssertionError
            positive(q, c)
            counts['pass'] += 1
            route = paths_for_support(q, c)
            _, slim = trim(q, c, route)
            assert sum(slim[1:Q]) <= 2 * Q**2 + q*(Q-q)
    print("large supports", dict(counts))


def threshold():
    for h in range(3, 73):
        q, Q = h, 2*h
        N = 15 * Q**3 + q
        for j in (-1, 0, 1):
            t = q*q + j*Q
            c = [0] * (Q + 1)
            c[1] = t
            c[Q] = (q*N - t)//Q
            c[0] = N - t - c[Q]
            if j < 0:
                try:
                    plan(q, c)
                except ValueError as e:
                    assert 'exceed' in str(e)
                    continue
                raise AssertionError
            positive(q, c)
    print("one-step threshold", 70*3)


if __name__ == "__main__":
    brute()
    tiny()
    many()
    threshold()
