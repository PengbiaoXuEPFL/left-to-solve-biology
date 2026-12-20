"""Integral polynomial exclusions for uniform CTLNs with a derangement."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, gcd, isqrt
import json


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def interlace(p, q):
    """P has one higher degree. Both must have positive leading coefficients."""
    if p[0] <= 0:
        return False
    while q:
        if q[0] <= 0:
            return False
        if len(q) == 1:
            return True
        a, b = p[0], q[0]
        c = b*p[1] - a*q[1]
        # Negative remainder of P by Q multiplied by b**2.
        r = [c*q[j-1] - b*b*p[j] + (a*b*q[j] if j < len(q) else 0)
             for j in range(2, len(p))]
        if r[0] <= 0:
            return False
        g = gcd(*r)
        p, q = q, [v//g for v in r]
    return True


def hurwitz(q):
    """For a real polynomial use the Routh array, with positive row rescalings."""
    if q[0] <= 0:
        return False
    a, b = list(q[::2]), list(q[1::2])
    for _ in range(len(q)-1):
        if b[0] <= 0:
            return False
        x, y = a[0], b[0]
        r = [y*a[j] - x*(b[j] if j < len(b) else 0) for j in range(1, len(a))]
        if r:
            if r[0] <= 0:
                return False
            g = gcd(*r)
            r = [v//g for v in r]
        a, b = b, r
    return True


def integer_factors(n, a, limit):
    """All monic degree n polynomials of trace a with c_2 <= limit, Re z < 1/3."""
    co = [1, -a]
    shifted = [1, n-3*a]
    powers = [3**j for j in range(n+1)]
    shift = [[comb(n-j, k-j)*powers[j] for j in range(k)] for k in range(n+1)]
    derivative = [[comb(n-j, n-k) for j in range(k+1)] for k in range(n+1)]

    def visit(k):
        if k == n+1:
            yield tuple(co)
            return
        offset = sum(x*y for x, y in zip(co, shift[k]))
        step = powers[k]
        first = (-offset)//step + 1
        if k == 2:
            last = limit
        elif k == 3:
            last = (shifted[1]*shifted[2]-1-offset)//step
        else:
            # Newton's inequality for the even or odd coefficient list.
            d, j = (n-k%2)//2, k//2
            upper = ((d-j+1)*(j-1)*shifted[k-2]**2)//((d-j+2)*j*shifted[k-4])
            last = (upper-offset)//step
        for v in range(first, last+1):
            shifted.append(offset+step*v)
            # Derivatives of a Hurwitz polynomial must be Hurwitz (Gauss-Lucas).
            if hurwitz([x*y for x, y in zip(shifted, derivative[k])]):
                co.append(v)
                yield from visit(k+1)
                co.pop()
            shifted.pop()

    yield from visit(2)


def complex_exclusion(loss):
    """Root bound in the seventh-degree Fourier block over Eisenstein integers."""
    size = 7
    # coefficient c_k=(A_k+i*sqrt(3)*B_k)/2, A_k and B_k of the same parity.
    # The coefficients of the real transformed polynomials are stored as E,O.
    bound = [isqrt((4*comb(7, k)**2 * 37**k)//(21**k)) for k in range(8)]
    counts = [0]*8
    a, b = [2, -4], [0, 0]
    e, o = [54, 0], [0, 54]

    def descendants(k):
        if k == 8:
            raise ArithmeticError("unexcluded Eisenstein polynomial")
        weights = [comb(7-j, k-j)*3**j for j in range(k)]
        u = sum(x*y for x, y in zip(a, weights))
        v = sum(x*y for x, y in zip(b, weights))
        mag = 3**k
        sign = (-1)**(k//2)
        mult = [comb(7-j, 7-k) for j in range(k)]
        ep = [x*y for x, y in zip(e, mult)]
        op = [x*y for x, y in zip(o, mult)][1:]
        dep = [(k-j)*x for j, x in enumerate(ep)]
        dop = [(k-1-j)*x for j, x in enumerate(op)]
        ra = range(-bound[k], bound[k]+1)
        if k == 2:
            ra = (4-3*(b[1]//2)**2+loss//2,)
        rb = range(-bound[k], bound[k]+1)
        # One of A_k,B_k sets E's new constant, the other sets O's.
        ce, co = [], []
        for value in (rb if k%2 else ra):
            val = (sign*3**((7-k)//2)*(v+mag*value) if k%2 else
                   sign*3**((6-k)//2)*(u+mag*value))
            if interlace(ep+[val], dep):
                ce.append((value, val))
        if not ce:
            return
        for value in (ra if k%2 else rb):
            val = (sign*3**((7-k)//2)*(u+mag*value) if k%2 else
                   -sign*3**((8-k)//2)*(v+mag*value))
            if interlace(op+[val], dop):
                co.append((value, val))
        for (i, ei), (j, oj) in product(ce, co):
            if (i-j)%2 or not interlace(ep+[ei], op+[oj]):
                continue
            counts[k] += 1
            a.append(j if k%2 else i)
            b.append(i if k%2 else j)
            e.append(ei)
            o.append(oj)
            descendants(k+1)
            a.pop()
            b.pop()
            e.pop()
            o.pop()

    for h in (0, 1, 2):
        b[1] = 2*h
        e[1] = 27*3*b[1]
        descendants(2)
    print("Eisenstein block, L =", loss, "surviving prefixes, k=2..7", counts[2:])

# Numerical data from woud420 PR 343, rechecked here from scratch.
# Each entry contains an integer weight in millionths, a prime, and f.
AUX = (
    (1252984, 2, (1, 0)),
    (663877, 2, (1, -1, 1)),
    (181661, 2, (1, -1, 2, -1)),
    (95649, 5, (1, -1, 3, -1)),
    (68799, 2, (1, -1, 3, -1, 1)),
    (46223, 3, (1, -2, 7, -8, 10, -5, 2)),
    (68011, 7, (1, -2, 7, -8, 11, -6, 2)),
    (51483, 5, (1, -2, 7, -8, 11, -6, 3)),
)
LINES = {0: 1402, 2: -180, 3: -1400, 4: -2930, 7: -8190,
         8: -10210, 10: -14740}
UNIT = 10**10


def poly_at(p, x):
    v = 0
    for c in p:
        v = v*x+c
    return v


def auxiliary_checks():
    require(sum(w for w, _, _ in AUX) <= 3000000, "weight sum")
    require(sum(w*(len(f)-1) for w, _, f in AUX) <= 6000000, "weighted degrees")
    for _, prime, f in AUX:
        d = len(f)-1
        require(prime in (2, 3, 5, 7) and f[0] == 1, "monic and prime")
        require(sum(map(abs, f)) <= 64, "coefficient bound")
        for j in range(1, d//2+1):
            for a in product(range(prime), repeat=j):
                r = list(f)
                for k in range(d-j+1):
                    for l in range(j):
                        r[k+l+1] -= r[k]*a[l]
                require(any(x % prime for x in r[-j:]), "auxiliary factor")
        if f != (1, 0):
            shifted = [sum(f[j]*3**j*comb(d-j, i-j) for j in range(i+1))
                       for i in range(d+1)]
            require(not hurwitz(shifted), "unusable auxiliary polynomial")


def log_bracket(a, b):
    """Bounds on UNIT*log(a/b) for 1 <= a/b <= 2."""
    require(0 < b <= a <= 2*b, "log range")
    u, v = a-b, a+b
    total = sum((2*UNIT*u**j)//(j*v**j) for j in range(1, 20, 2))
    return total, total+11


LOG2 = log_bracket(2, 1)


def upper_log(a, b):
    require(min(a, b) > 0, "positive log argument")
    e = a.bit_length()-b.bit_length()
    a <<= max(0, -e)
    b <<= max(0, e)
    if a < b:
        e -= 1
        a *= 2
    return log_bracket(a, b)[1] + e*LOG2[int(e > 0)]


def norm_coefficients(f, a):
    """Numerator of |f(a/3+i sqrt(u))|^2 with denominator 9^d."""
    d = len(f)-1
    # Form 3^d f(a/3+X) in ascending degree.
    z = [sum(f[d-k]*comb(k, j)*a**(k-j)*3**(d-k+j)
             for k in range(j, d+1)) for j in range(d+1)]
    out = [0]*(d+1)
    for parity in (0, 1):
        c = [(-1)**j*x for j, x in enumerate(z[parity::2])]
        for i, x in enumerate(c):
            for j, y in enumerate(c):
                out[parity+i+j] += x*y
    require(out[-1] == 9**d, "norm")
    return out[::-1]


def certify_line(t, bound):
    """x=(1-t)/3. Enclose the auxiliary potential at 0 <= y^2 <= 64."""
    a = 1-t
    data = [(w, norm_coefficients(f, a)) for w, _, f in AUX]
    scale = 1 << 26
    stack = [(0, 64*scale)]
    leaves = 0
    while stack:
        lo, hi = stack.pop()
        penalty = 0
        for w, coeff in data:
            u = v = coeff[0]
            pow_scale = 1
            for c in coeff[1:]:
                pow_scale *= scale
                u = (u*lo if u >= 0 else u*hi) + c*pow_scale
                v = (v*hi if v >= 0 else v*lo) + c*pow_scale
            penalty += w*upper_log(v, pow_scale*coeff[0])
        # lo/scale - a^2/9 - bound/1000 > penalty/(2e6*UNIT)
        left = (9000*lo - (1000*a*a + 9*bound)*scale)*2000000*UNIT
        if left > penalty*9000*scale:
            leaves += 1
        else:
            require(hi-lo > 1, "vertical subdivision")
            mid = (lo+hi)//2
            stack.extend(((lo, mid), (mid, hi)))
    return leaves


def verify_potential():
    require(18*UNIT < 8*21*3**21, "log tail")
    auxiliary_checks()
    print("Verified subinterval counts", [certify_line(t, b) for t, b in LINES.items()])

def polygon(i):
    left = max(j for j in LINES if j <= i)
    if left == i:
        return LINES[i]
    right = min(j for j in LINES if j >= i)
    return ((right-i)*LINES[left]+(i-left)*LINES[right])//(right-left)


@lru_cache(None)
def potential_bound(h, a, cap):
    """Lower bound on L for h roots of trace a and 0 < 1-3 Re z <= cap."""
    options = [0] if a == 0 else []
    for m in range(1, h+1):  # number of nonzero roots
        total = m-3*a
        if not 0 < total <= m*cap:
            continue
        copies, remainder = divmod(total, cap)
        value = copies*polygon(cap)+(m-copies)*polygon(0)
        if remainder:
            value += polygon(remainder)-polygon(0)
        bound = value//1000+1
        options.append(bound + ((a-bound) % 2))
    require(options, "feasible trace")
    return min(options)


def verify_factor_bounds():
    # Compute the lower bounds for traces 1,2,3,4 by ruling out smaller c_2.
    for h, a, b in ((7, 1, 3), (10, 2, 7), (10, 3, 12), (13, 4, 17)):
        require(not list(integer_factors(h, a, b)), "low cost integer factor")
    # For trace 4 at degrees 14 to 16 with no zero roots the polygon suffices.
    for h in (14, 15, 16):
        require((h-1)*polygon(0)+polygon(h-12) > 18000,
                "trace-four extension")
    # Q is degree seven in the exceptional quotient, with 12 <= L <= 16.
    polys = list(integer_factors(7, 2, 10))
    require(len(polys) == 53, "quotient count")
    require(all(q[2] >= 9 or q[-1] % 2 for q in polys), "quotient parity")
    print("Quotient counts by c_2", sorted(Counter(q[2] for q in polys).items()))


def cost(h, a):
    value = potential_bound(h, a, 10)
    for aa, hh, b in ((1, 7, 7), (2, 10, 12), (3, 10, 17), (4, 16, 20)):
        if a == aa and h <= hh:
            value = max(value, b)
    return value


def partitions(n, smallest=2):
    if not n:
        yield ()
    for j in range(smallest, n+1):
        for rest in partitions(n-j, j):
            yield (j,) + rest


def phi(r):
    return sum(gcd(i, r) == 1 for i in range(1, r+1))


def dimensions(parts):
    return {r: phi(r)*sum(j%r == 0 for j in parts)-int(r == 1)
            for r in range(1, max(parts)+1) if any(j%r == 0 for j in parts)}


def balanced_square(a, length):
    q, r = divmod(a, length)
    return (length-r)*q*q+r*(q+1)**2


def prime_filter(parts, traces):
    """Rule out a singleton prime orbit or an impossible second moment."""
    for p, a in traces.items():
        if p < 3 or phi(p) != p-1 or any(j > p and j%p == 0 for j in parts):
            continue
        k = parts.count(p)
        if a < 0 or a > k*(p-1) or (k == 1 and a > 0):
            return False
        squares = balanced_square(a, (p-1)//2)
        # Multiply the squared second moment inequality by 18.
        if p*(2*k*k+9*squares) - 2*(k+3*a)**2 > 2*((p-1)*k-3*a)**2:
            return False
    return True


def partition_check():
    # The graph is regular of positive row sum d and has n <= 23 vertices.
    slopes = [(LINES[b]-LINES[a], b-a) for a, b in zip(LINES, list(LINES)[1:])]
    require(all(x*v >= y*u for (x,u),(y,v) in zip(slopes, slopes[1:])),
            "concavity")
    for d in (1, 2, 3):
        require(potential_bound(22, d, 1+3*d) > d*d, "small d")
    require(potential_bound(20, 4, 10) > 16, "d=4 through 20 nonzero roots")
    for m in (21, 22):
        require(potential_bound(m, 4, 8) > 16, "d=4 split case")
    counts = Counter()
    last = []
    for n in range(2, 24):
        for parts in partitions(n):
            if len(parts) == 1:  # circulant
                continue
            dims = dimensions(parts)
            require(sum(dims.values()) == n-1, "Fourier dimensions")
            require(max(dims.values()) <= 20, "d=4 component size")
            counts["partitions"] += 1
            if n <= 16 or len(dims) > n-1-15:
                continue
            ranges = [range(-1, (h+2)//3) for h in dims.values()]
            for values in product(*ranges):
                d = sum(values)
                if not 5 <= d <= 7:
                    continue
                counts["trace vectors"] += 1
                traces = dict(zip(dims, values))
                budget = d*d-sum(cost(h, traces[r]) for r,h in dims.items())
                if budget < 0:
                    continue
                counts["pass cost"] += 1
                if 2 in dims and all(j == 2 or j%2 for j in parts):
                    if 2*traces[2] > budget:
                        continue
                if not prime_filter(parts, traces):
                    continue
                last.append((parts, d, tuple(traces.items()), budget))
    expected = [
        ((11, 11), 5, ((1, 0), (11, 5)), 2),
        ((2, 3, 3, 3, 3, 3, 3, 3), 6, ((1, 2), (2, 0), (3, 4)), 4),
    ]
    print("Orbit enumeration", dict(counts), "last cases", last)
    require(last == expected, "unexpected orbit type")
    # At (11,11), any imbalance increases the least sum of squares by >=2.
    require(11*(2*2*2+9*7)-2*(2+3*5)**2 > 2*(10*2-3*5)**2,
            "uniform opposite-offset counts")
    require(2*(25*36+10) < 11*9*36, "discriminant Parseval contradiction")
    complex_exclusion(20)
    complex_exclusion(22)

# Seven-by-seven cyclic part from the M22 graph in woud420's PR 343.
BASE = (
    (2, 0, 0, 1, 1, 7, 0),
    (0, 2, 6, 1, 1, 0, 2),
    (1, 0, 4, 1, 0, 6, 1),
    (0, 2, 0, 4, 5, 3, 0),
    (6, 0, 6, 0, 0, 0, 2),
    (0, 7, 1, 0, 0, 0, 5),
    (0, 0, 6, 3, 2, 4, 0),
)


def witness():
    rows = []
    for a in range(3):
        for i, row in enumerate(BASE):
            sources = {7*((a+b)%3)+j for j, mask in enumerate(row)
                       for b in range(3) if mask & (1 << b)}
            if i == 4:
                sources.add(21+a)
            rows.append(sources)
    for _ in range(3):
        rows.append({7*a+j for a in range(3) for j in (0, 5)})
    return rows


def shift(i):
    return (i+7)%21 if i < 21 else 21+(i-20)%3


def multiply(a, b):
    c = [0]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            c[j+k] += x*y
    return c


def characteristic(A):
    """det(XI-A) via integer matrix traces and Newton's identities."""
    n = len(A)
    power = [[int(i == j) for j in range(n)] for i in range(n)]
    trace = [0]
    c = [1]
    cols = list(zip(*A))
    for k in range(1, n+1):
        power = [[sum(a*b for a,b in zip(row,col)) for col in cols] for row in power]
        trace.append(sum(power[i][i] for i in range(n)))
        new, rem = divmod(-sum(c[j]*trace[k-j] for j in range(k)), k)
        require(rem == 0, "Newton division")
        c.append(new)
    return c


def positive_minors(c):
    """All leading Hurwitz determinants by fraction-free elimination."""
    n = len(c)-1
    H = [[c[2*j+1-i] if 0 <= 2*j+1-i <= n else 0 for j in range(n)]
         for i in range(n)]
    prev = 1
    for k in range(n):
        pivot = H[k][k]
        require(pivot > 0, "Hurwitz minor")
        for i in range(k+1, n):
            for j in range(k+1, n):
                H[i][j], rem = divmod(pivot*H[i][j]-H[i][k]*H[k][j], prev)
                require(rem == 0, "Hurwitz division")
        prev = pivot


def certify_witness():
    N = witness()
    require(len(N) == 24 and len({shift(i) for i in range(24)}) == 24, "size")
    for i, row in enumerate(N):
        require(i not in row and len(row) == 6 and min(row) >= 0 and max(row) < 24,
                "nonclique simple digraph")
        require(i != shift(i) and N[shift(i)] == {shift(j) for j in row}
                and shift(shift(shift(i))) == i, "derangement")
    f = [1,-2,8,-10,14,-9,5,-1]
    c = characteristic([[-int(j in row) for j in range(24)] for row in N])
    require(c == multiply(multiply(multiply(f, f), f), [1, 6, 0, 0]), "factorization")
    # At t=33/10 the quotient factor transforms to 33^7 f((X+10)/33).
    shifted = [sum(f[j]*33**j*10**(k-j)*comb(7-j, k-j) for j in range(k+1))
               for k in range(8)]
    positive_minors(shifted)
    # For eps=1/4, delta=1/2 and theta=1, A is four times the active Jacobian.
    A = [[-4 if j == i else (-6 if j in row else -3) for j in range(24)]
         for i, row in enumerate(N)]
    require(all(4*sum(row)+4*91 == 0 for row in A), "equilibrium 4/91")
    c = characteristic(A)
    positive_minors(c)
    require(hurwitz(c), "Routh cross-check")
    print("Missing-input masks", [sum(1 << j for j in row) for row in N])
    print("Full support at standard weights, x_i = 4/91, all 24 Hurwitz minors positive")

# Rigidity at order 24. The arguments in sections 7 and 8 use t >= 33/10.
F7 = (1, -2, 8, -10, 14, -9, 5, -1)


def shifted_root_test(p, a, b):
    """True exactly when the real parts of the roots of p are below b/a."""
    n = len(p)-1
    q = [sum(p[j]*comb(n-j, k-j)*a**j*b**(k-j) for j in range(k+1))
         for k in range(n+1)]
    return hurwitz(q)


def line11(z):
    """Round the lower bound on 1000 H down at u=z/11."""
    lo = max(i for i in LINES if 11*i <= z)
    hi = min(i for i in LINES if 11*i >= z)
    if lo == hi:
        return LINES[lo]
    return ((11*hi-z)*LINES[lo]+(z-11*lo)*LINES[hi])//(11*(hi-lo))


@lru_cache(None)
def loss33(h, a):
    bounds = [0] if a == 0 else []
    for m in range(1, h+1):
        if 10*m <= 33*a:
            continue
        z = 11*(m-3*a)-(m-1)
        require(1 < z <= 110, "line range")
        w = ((m-1)*line11(1)+line11(z))//1000+1
        bounds.append(w+(a-w)%2)
    return min(bounds)


def cost33(h, a):
    w = loss33(h, a)
    for trace, degree, bound in ((1, 7, 7), (2, 10, 12), (3, 11, 17), (3, 10, 19)):
        if a == trace and h <= degree:
            w = max(w, bound)
    return w


def check24():
    for d in (1, 2, 3):
        require(potential_bound(23, d, 1+3*d) > d*d, "small degree at 24")
    require(loss33(23, 4) > 16, "degree four at 24")
    require(not list(integer_factors(11, 3, 12)), "trace three 11")
    tiny = list(integer_factors(10, 3, 13))
    require(len(tiny) == 3 and not any(shifted_root_test(p, 33, 10) for p in tiny),
            "trace three 10")
    sevens = list(integer_factors(7, 2, 10))
    require([p for p in sevens if shifted_root_test(p, 33, 10)] == [F7],
            "unique seven-dimensional quotient")
    final = []
    counts = Counter()
    for part in partitions(24):
        if len(part) == 1:
            continue
        counts["partitions"] += 1
        dim = dimensions(part)
        require(sum(dim.values()) == 23, "total Fourier degree")
        high = [(10*h-1)//33 for h in dim.values()]
        if sum(high) < 5:
            continue
        for vec in product(*(range(-2, v+1) for v in high)):
            d = sum(vec)
            if d < 5:
                continue
            require(d <= 6, "trace limit")
            counts["trace vectors"] += 1
            tr = dict(zip(dim, vec))
            spare = d*d-sum(cost33(h, tr[r]) for r,h in dim.items())
            if spare < 0:
                continue
            if 2 in dim and all(j == 2 or j%2 for j in part) and 2*tr[2] > spare:
                continue
            if not prime_filter(part, tr):
                continue
            final.append((part, d, tuple(tr.items()), spare))
    require(final == [
        ((2,)*10+(4,), 6, ((1,3),(2,3),(4,0)), 0),
        ((2,)*4+(4,)*4, 6, ((1,2),(2,2),(4,2)), 0),
        ((2,11,11), 5, ((1,0),(2,0),(11,5)), 2),
        ((3,)*8, 6, ((1,2),(3,4)), 4)
    ], "order 24 orbit search")
    print("Order 24", dict(counts), final)


def eight():
    """Enumerate the degree-eight complex Fourier block at t=33/10."""
    require(12*1089+2*716 < 40*1089//3, "absolute-square bound")
    bound = [isqrt(4*comb(8,k)**2 * 5**k // 3**k) for k in range(9)]
    base = F7+(0,)
    survivors = []
    counts = [0]*9
    a, b = [2, -4], [0, 0]
    e, o = [162, 0], [0, 756]
    def visit(k):
        if k == 9:
            survivors.append((tuple(a),tuple(b)))
            return
        w = [comb(8-j,k-j)*10**(k-j)*33**j for j in range(k)]
        u = sum(x*y for x,y in zip(a,w))
        v = sum(x*y for x,y in zip(b,w))
        step = 33**k
        sign = (-1)**(k//2)
        mult = [comb(8-j,k-j) for j in range(k)]
        ep = [x*y for x,y in zip(e,mult)]
        op = [x*y for x,y in zip(o,mult)][1:]
        de = [(k-j)*x for j,x in enumerate(ep)]
        do = [(k-1-j)*x for j,x in enumerate(op)]
        # A_k is twice the real part, reduced modulo the ideal (1-omega).
        start = -bound[k]+(2*base[k]+bound[k])%3
        ra = range(start,bound[k]+1,3)
        if k == 2:
            ra = (16-3*(b[1]//2)**2,)
        rb = range(-bound[k],bound[k]+1)
        ce, co = [], []
        for y in (rb if k%2 else ra):
            z = sign*3**((9-k)//2)*((v if k%2 else u)+step*y)
            if interlace(ep+[z], de):
                ce.append((y,z))
        if not ce:
            return
        for y in (ra if k%2 else rb):
            z = sign*3**((8-k)//2)*((u+step*y) if k%2 else -v-step*y)
            if interlace(op+[z], do):
                co.append((y,z))
        for (l,x),(r,y) in product(ce,co):
            if (l-r)%2 or not interlace(ep+[x],op+[y]):
                continue
            counts[k] += 1
            a.append(r if k%2 else l)
            b.append(l if k%2 else r)
            e.append(x)
            o.append(y)
            visit(k+1)
            e.pop()
            o.pop()
            a.pop()
            b.pop()

    for h in range(3):
        b[1] = 2*h
        e[1] = 81*33*b[1]
        visit(2)
    require(survivors == [(tuple(2*i for i in base),(0,)*9)], "unique Fourier block")
    print("Order 24 Eisenstein prefix counts", counts[2:], "polynomial", base)


def cutoff():
    low = 3304727284678038355885812834461068784962503863
    den = 10**45
    require(10*low > 33*den, "lower comparison")
    require(shifted_root_test(F7,low,den), "strict lower threshold")
    require(not shifted_root_test(F7,low+1,den), "upper threshold")
    print("Threshold in (L/D, (L+1)/D], L =", low, "D =", den)


def main():
    certify_witness()
    verify_potential()
    verify_factor_bounds()
    partition_check()
    check24()
    eight()
    cutoff()
    # This is the yes/no answer to part (b), existence at standard parameters.
    # The order 24 minimum has the two extra restrictions stated in the README.
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
