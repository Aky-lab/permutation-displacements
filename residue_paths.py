"""Permutations of prescribed differences via moves of occupied residues.

The output is a list of (tuple_of_offsets, repetition_count) blocks.  Subtract
the mean q from each offset to get pi(i)-i.  No imports beyond the stdlib.
"""

from collections import Counter, deque
from math import gcd


def endpoints(q, Q, N):
    start = set(range(q))
    end = {(i + N) % Q for i in start}
    return sorted(start - end), sorted(end - start)


def paths_for_support(q, stock):
    """Shortest paths ignoring counts. Sufficient at high multiplicity."""
    Q = len(stock) - 1
    N = sum(stock)
    send, take = endpoints(q, Q, N)
    jumps = [r for r in range(1, Q) if stock[r]]
    step = gcd(Q, *jumps)
    if q % step and N % step:
        raise ValueError("unbalanced residue classes")
    todo = deque([0])
    parent = {0: None}
    while todo:
        x = todo.popleft()
        for r in jumps:
            y = (x + r) % Q
            if y not in parent:
                parent[y] = x
                todo.append(y)
    paths = []
    for x in send:
        y = next(y for y in take if (y - x) % step == 0)
        take.remove(y)
        back = []
        z = (y - x) % Q
        while z is not None:
            back.append((x + z) % Q)
            z = parent[z]
        paths.append(tuple(reversed(back)))
    return shorten(q,Q,N,paths)



def shorten(q, Q, N, paths):
    """Cancel directed cycles across paths, then extract unit paths."""
    edges = [Counter() for _ in range(Q)]
    for path in paths:
        for x,y in zip(path,path[1:]):
            edges[x][y] += 1
    # Delete one cycle at a time using a depth-first stack.
    while True:
        done=set()
        found=False
        for start in range(Q):
            if start in done: continue
            stack=[(start, iter(edges[start]))]
            active={start:0}
            while stack:
                x,it=stack[-1]
                y=next(it,None)
                if y is None:
                    stack.pop()
                    done.add(x)
                    del active[x]
                elif y in active:
                    cycle=[u for u,_ in stack[active[y]:]]+[y]
                    for u,v in zip(cycle,cycle[1:]):
                        edges[u][v]-=1
                        if not edges[u][v]: del edges[u][v]
                    found=True
                    break
                elif y not in done:
                    active[y]=len(stack)
                    stack.append((y,iter(edges[y])))
            if found: break
        if not found: break
    send,take=endpoints(q,Q,N)
    result=[]
    for start in send:
        path=[start]
        while path[-1] not in take:
            x=path[-1]
            y=next(iter(edges[x]))
            edges[x][y]-=1
            if not edges[x][y]:del edges[x][y]
            path.append(y)
        take.remove(path[-1])
        result.append(tuple(path))
    assert not any(edges) and sum(len(p)-1 for p in result)<=q*(Q-q)
    return result

def split_walk(jumps, Q):
    """Break a closed list of jumps into simple directed cycles modulo Q."""
    path = [0]
    index = {0: 0}
    for r in jumps:
        z = (path[-1] + r) % Q
        if z in index:
            i = index[z]
            yield path[i:] + [z]
            while len(path) > i + 1:
                del index[path.pop()]
        else:
            index[z] = len(path)
            path.append(z)
    assert path == [0]


def legal_order(path, occupied):
    """The first vertex is marked, the last free, unless a cycle."""
    closed = path[0] == path[-1]
    n = len(path) - 1
    follows = [[] for _ in range(n)]
    left = [0] * n
    for i in range(0 if closed else 1, n):
        incoming, outgoing = (i - 1) % n, i
        a, b = (outgoing, incoming) if path[i] in occupied else (incoming, outgoing)
        follows[a].append(b)
        left[b] += 1
    todo = deque(i for i in range(n) if not left[i])
    done = 0
    while todo:
        i = todo.popleft()
        yield path[i], path[i + 1]
        done += 1
        for j in follows[i]:
            left[j] -= 1
            if left[j] == 0:
                todo.append(j)
    assert done == n


def period(occupied, Q, moves=(), size=None):
    """One pass over residues, or a prefix. Perform the moves in place."""
    if size is None:
        size = Q
    jumps = dict(moves)
    word = []
    for i in range(size):
        if i in jumps:
            j = jumps[i]
            assert i in occupied and j not in occupied
            word.append((j - i) % Q)
            occupied.remove(i)
            occupied.add(j)
        else:
            word.append(Q if i in occupied else 0)
    return tuple(word)


def route(q, Q, N, middle, paths):
    """List of full periods with one nontrivial jump per period."""
    occupied = set(range(q))
    send, take = endpoints(q, Q, N)
    assert sorted(p[0] for p in paths) == send
    assert sorted(p[-1] for p in paths) == take
    for p in paths:
        assert len(set(p)) == len(p) and set(p) <= set(range(Q))
        for x, y in zip(p, p[1:]):
            middle[(y - x) % Q] -= 1
    if min(middle) < 0:
        raise ValueError("paths exceed available offsets")
    steps = (r for r in range(1, Q) for _ in range(middle[r]))
    for cycle in split_walk(steps, Q):
        r = (cycle[1] - cycle[0]) % Q
        i = min(q - 1, Q - 1 - r)
        a = [(x + i - cycle[0]) % Q for x in cycle]
        assert a[0] < q <= a[1]
        for move in legal_order(a, occupied):
            yield period(occupied, Q, [move])
    for p in paths:
        for move in legal_order(p, occupied):
            yield period(occupied, Q, [move])
    assert occupied == {(i + N) % Q for i in range(q)}


def trim(q, stock, paths):
    """Remove full rotations, keeping the length modulo Q and the paths."""
    Q = len(stock) - 1
    available = list(stock)
    total = sum(stock)
    used = Counter((y - x) % Q for p in paths for x, y in zip(p, p[1:]))
    for r, count in used.items():
        available[r] -= count
    if min(available) < 0:
        raise ValueError("paths exceed available offsets")
    imbalance = sum((r - q) * c for r, c in used.items())
    if imbalance > 0:
        available[0] -= imbalance // q
    else:
        available[Q] -= (-imbalance) // (Q - q)
    L = min(2 * Q * Q + q*(Q-q), available[0] // (Q - q), available[Q] // q)
    if L < 0:
        raise ValueError("too few extreme requests for this construction")
    available[0] -= L * (Q - q)
    available[Q] -= L * q
    removed = []
    if available[q]:
        removed.append(((q,), available[q]))
    for a in range(1, q + 1):
        for b in range(1, Q - q + 1):
            t = min(available[q - a] // b, available[q + b] // a)
            if t:
                available[q - a] -= b * t
                available[q + b] -= a * t
                removed.append(((q + b,) * a + (q - a,) * b, t))
    # Keep fewer than Q rotations to preserve the residue.  Any Q
    # consecutive block lengths contain a nonempty zero-sum sublist.
    retained = []
    for word, c in removed:
        retained.extend([word] * (c % Q))
    while len(retained) >= Q:
        hit = {0: 0}
        s = 0
        for j in range(1, Q + 1):
            s = (s + len(retained[j - 1])) % Q
            if s in hit:
                del retained[hit[s]:j]
                break
            hit[s] = j
    keep = Counter(retained)
    plain = []
    slim = list(stock)
    for word, k in removed:
        t = k - keep[word]
        if t:
            plain.append((word, t))
            for r in word:
                slim[r] -= t
    assert (total - sum(slim)) % Q == 0
    return plain, slim


def plan(q, stock, paths=None):
    Q = len(stock) - 1
    N = sum(stock)
    assert 0 < q < Q and min(stock) >= 0
    assert sum(i * c for i, c in enumerate(stock)) == N * q
    if paths is None:
        paths = paths_for_support(q, stock)
    paths = shorten(q,Q,N,paths)
    plain, slim = trim(q, stock, paths)
    periods = list(route(q, Q, N, slim.copy(), paths))
    stay, tail = divmod(sum(slim), Q)
    stay -= len(periods)
    if stay < 0:
        raise ValueError("insufficient slack for this route")
    if stay:
        plain.append((period(set(range(q)), Q), stay))
    plain.extend((word, 1) for word in periods)
    if tail:
        plain.append((period({(i + N) % Q for i in range(q)}, Q, size=tail), 1))
    return plain


def replay(q, stock, words):
    """Verify target ranks as integers, with skipping of stationary repeats."""
    Q = len(stock) - 1
    left = list(stock)
    pending = set(range(q))
    for block, repeats in words:
        assert repeats > 0
        prev = pending.copy()
        for i, r in enumerate(block):
            left[r] -= repeats
            assert i + r not in pending
            pending.add(i + r)
            assert i in pending
            pending.remove(i)
        pending = {x - len(block) for x in pending}
        assert repeats == 1 or pending == prev
    assert pending == set(range(q)) and not any(left)


def expand(words):
    for word, k in words:
        for _ in range(k):
            yield from word
