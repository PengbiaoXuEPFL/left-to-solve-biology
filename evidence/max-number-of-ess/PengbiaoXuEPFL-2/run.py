"""A 54-strategy integer partnership game with exactly 3,021,783,856 ESSs.

Independent labeled-tree enumeration and exact stationary point checks.
All row labels, column labels and strategy indices start at zero.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import prod

if not __debug__:
    raise SystemExit(1)

ROWS = tuple(range(5))
MASKS = (7, 7, 13, 13, 14, 14, 14, 21, 21, 22, 22, 25, 25, 26, 26, 26, 26, 28)
QUOTA = (2, 3, 3, 3, 3)
D = (-79, -7, 29, 63, -6)
# Three h entries in lexicographic pair order followed by the three u entries.
DATA = (
    (1204, 1888, 2248, -2248, -1480, 396),
    (1204, 1600, 1384, -1148, -1532, -2248),
    (-1796, -1616, -1646, 2248, -2248, -1882),
    (-1796, -1616, -1646, 2248, -2248, -1882),
    (-2176, -2212, -2231, 2248, -2029, -2248),
    (-2196, -2223, -2248, 2248, -2048, -2248),
    (-2212, -2248, -2230, 2248, -2030, -2248),
    (-404, -1496, -320, 1920, 2248, 1656),
    (-1244, -1496, -1184, 1696, -2248, 1384),
    (-2048, -2084, -2048, 1900, -2248, 2248),
    (-2048, -2084, -2048, 1900, -2248, 2248),
    (104, -1880, 86, -1600, 2248, -2248),
    (-1336, -1520, -1354, 1914, -2248, 1626),
    (-2144, -2248, -2144, 2248, -2248, 2144),
    (-2144, -2248, -2144, 2248, -2248, 2144),
    (-2144, -2248, -2144, 2248, -2248, 2144),
    (-2144, -2248, -2144, 2248, -2248, 2144),
    (-2248, -2248, -2248, -2048, -2248, 2248),
)
W = len(MASKS)
COLS = tuple(range(W))
L = 10**10
T = 10**70
MASS = W * L
RANK = W + 4
N = 3021783856
CELLS = tuple(tuple(i for i in ROWS if m >> i & 1) for m in MASKS)
KEYS = tuple((i, c) for c in COLS for i in CELLS[c])
INDEX = {p: j for j, p in enumerate(KEYS)}
DEMAND = tuple(q * L + 4 * L // 5 - 4 * d for q, d in zip(QUOTA, D))
PAIR = tuple(dict(zip(combinations(rows, 2), data[:3])) for rows, data in zip(CELLS, DATA))
FIELD = tuple(dict(zip(rows, data[3:])) for rows, data in zip(CELLS, DATA))


def weight(c, i, j):
    return 0 if i == j else L + 5 * PAIR[c][tuple(sorted((i, j)))]


def matrix():
    """All entries of A, using the Gram expansion of the margin penalty."""
    total = W * L**2 + sum(x*x for x in DEMAND)

    def entry(p, q):
        i, c = p
        j, e = q
        gram = MASS**2 * (int(i == j) + int(c == e))
        gram -= MASS * (DEMAND[i] + DEMAND[j] + 2*L)
        gram += total
        reward = -weight(c, i, j) if c == e else 0
        return MASS**2 * reward + MASS * L * (FIELD[c][i] + FIELD[e][j]) - T * gram

    A = tuple(tuple(entry(p, q) for q in KEYS) for p in KEYS)
    assert len(A) == len(INDEX) == 54
    assert A == tuple(zip(*A))
    return A


def uniform_bounds():
    assert len(DATA) == W and len(QUOTA) == len(D) == 5
    assert L % 5 == sum(D) == 0 and sum(DEMAND) == MASS
    assert sum(QUOTA) == W - 4
    assert all(len(rows) == 3 for rows in CELLS)
    assert max(abs(t) for line in DATA for t in line) * 100 <= L
    assert all(99*L <= 100*weight(c, i, j) <= 101*L
               for c in COLS for i, j in combinations(CELLS[c], 2))
    # The margin error is < 1 at any local maximum.
    assert T > 4*L*MASS**2 + 2*L**2*MASS
    assert min(DEMAND) > 1
    assert W + 5 + 4*sum(map(abs, D)) < L//5
    assert all((q+1)*(L-1) > target+1 for q, target in zip(QUOTA, DEMAND))
    # For a tree, the negative restricted quadratic form dominates beta I.
    divisor = RANK * (RANK+1)
    beta = T // divisor - 4*L
    assert beta > 0 and 4*L*MASS + RANK*L**2 <= 100*L**2
    # The correction norm is <= 100 L^2 / beta.
    assert 5*4*L*100*L**2 < beta and L//10 > 1


def rooted_trees():
    """Prüfer decoding, with edges directed away from the centroid."""
    for word in product(ROWS, repeat=3):
        active = set(ROWS)
        adj = [[] for _ in ROWS]
        for p, i in enumerate(word):
            j = min(active.difference(word[p:]))
            active.remove(j)
            adj[j].append(i)
            adj[i].append(j)
        i, j = sorted(active)
        adj[j].append(i)
        adj[i].append(j)
        centers = [t for t in ROWS if max(len(adj[z]) for z in adj[t]) <= 2
                   and sum(len(adj[z]) for z in adj[t]) == 4]
        assert len(centers) == 1
        c = centers[0]
        edges = []
        for i in adj[c]:
            branch = (i,) + tuple(j for j in adj[i] if j != c)
            edges.append((c, i, branch))
            if len(branch) == 2:
                edges.append((i, branch[1], branch[1:]))
        assert len(edges) == 4
        yield tuple(edges)


@lru_cache(maxsize=None)
def completions(masks, q):
    """Coefficient of X^q in the product of the remaining labeled column sums."""
    if not masks:
        return int(not any(q))
    return sum(completions(masks[:-1], q[:i] + (q[i]-1,) + q[i+1:])
               for i in ROWS if q[i] and masks[-1] >> i & 1)


@lru_cache(maxsize=None)
def multiplicity(split):
    return completions(tuple(MASKS[c] for c in COLS if c not in split), QUOTA)


def alternatives(edge):
    i, j, side = edge
    b = L - len(side)*(L//5) - 4*sum(D[t] for t in side)
    a = L-b
    assert min(a, b) > L//10
    for c in COLS:
        if i not in CELLS[c] or j not in CELLS[c]:
            continue
        k = sum(CELLS[c])-i-j
        f = FIELD[c]
        step = L*(f[i]-f[j]) + weight(c, i, j)*(a-b)
        gap = L*(f[k]-f[i]) + weight(c, i, j)*b - weight(c, k, i)*a - weight(c, k, j)*b
        yield c, i, j, k, step, gap


def placements(edges):
    for records in product(*(alternatives(e) for e in edges)):
        split = tuple(r[0] for r in records)
        if len(set(split)) != 4:
            continue
        n = multiplicity(tuple(sorted(split)))
        if not n:
            continue
        v = [0]*5
        for _, i, j, _, step, _ in records:
            v[j] = v[i]+step
        assert 10*(max(v)-min(v)) < 9*L**2
        gaps = [v[k]-v[i]+g for _, i, _, k, _, g in records]
        assert all(abs(g) >= 1 for g in gaps)
        yield split, n, sum(g > 0 for g in gaps)


def expand(edges, split):
    """Every labeled singleton completion of this one passing placement."""
    left = tuple(c for c in COLS if c not in split)
    fixed = tuple(INDEX[u, c] for (i, j, _), c in zip(edges, split) for u in (i, j))

    def visit(t, q, cells):
        if not t:
            assert not any(q)
            yield tuple(sorted(cells))
            return
        c = left[t-1]
        for i in CELLS[c]:
            if not q[i]:
                continue
            new = q[:i] + (q[i]-1,) + q[i+1:]
            if completions(tuple(MASKS[x] for x in left[:t-1]), new):
                yield from visit(t-1, new, cells+(INDEX[i, c],))

    yield from visit(len(left), QUOTA, fixed)


def support_list():
    for edges in rooted_trees():
        for split, _, positive in placements(edges):
            if not positive:
                yield from expand(edges, split)


def direct(A, I):
    """Bareiss on the negative projected Hessian, followed by scaled back substitution."""
    assert len(I) == len(set(I)) == RANK
    last = I[-1]
    n = len(I)-1
    rows = [[A[i][last]+A[j][last]-A[i][j]-A[last][last] for j in I[:-1]]
            + [A[i][last]-A[last][last]] for i in I[:-1]]
    prev = 1
    for c in range(n):
        pivot = rows[c][c]
        assert pivot > 0
        for i in range(c+1, n):
            for j in range(c+1, n+1):
                value = pivot*rows[i][j]-rows[i][c]*rows[c][j]
                rows[i][j], rem = divmod(value, prev)
                assert rem == 0
        prev = pivot
    numer = [0]*n
    for i in range(n-1, -1, -1):
        rhs = prev*rows[i][n]-sum(rows[i][j]*numer[j] for j in range(i+1, n))
        numer[i], rem = divmod(rhs, rows[i][i])
        assert rem == 0
    numer.append(prev-sum(numer))
    assert min(numer) > 0
    values = [sum(row[j]*t for j, t in zip(I, numer)) for row in A]
    assert all(values[i] == values[last] if i in I else values[i] < values[last]
               for i in range(len(A)))


def main():
    uniform_bounds()
    A = matrix()
    states = Counter()
    supports = Counter()
    seen = set()
    for edges in rooted_trees():
        seen.add(frozenset(tuple(sorted((i, j))) for i, j, _ in edges))
        tested = False
        for split, n, positive in placements(edges):
            states[positive] += 1
            supports[positive] += n
            if not positive and not tested:
                direct(A, next(expand(edges, split)))
                tested = True
        assert tested
    assert len(seen) == 125
    assert states == {0: 74786, 1: 2773, 2: 13}
    assert supports == {0: N, 1: 111334360, 2: 488168}
    assert supports.total() == 3133606384
    assert N > 3002782560
    assert 1498167712696**54 < N*10**(12*54) < 1498167712697**54
    print('{"interval": ["%d", "%d"]}' % (supports[0], supports[0]))


if __name__ == '__main__':
    main()
