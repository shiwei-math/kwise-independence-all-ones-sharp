"""Exact finite controls for the all-ones bounds. No packages or network."""
import sys

if not __debug__:
    print("GUARD: assertions disabled", file=sys.stderr)
    sys.exit(1)

from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, prod


BIASES = (Q(1, 9), Q(1, 4), Q(1, 3), Q(1, 2), Q(2, 3), Q(3, 4), Q(8, 9))
# Fields are (n, k, p), exact maximum, unconditioned bound, best conditioned bound.
WITNESSES = (
    ((4, 2, Q(1, 2)), Q(1, 6), Q(1, 5), Q(1, 5)),
    ((5, 2, Q(1, 2)), Q(1, 6), Q(1, 6), Q(1, 6)),
    ((12, 6, Q(1, 4)), Q(11, 86016), Q(1, 6571), Q(1, 6976)),
    ((12, 8, Q(1, 4)), Q(7, 655360), Q(1, 46666), Q(1, 77824)),
    ((13, 9, Q(1, 4)), Q(7, 2621440), Q(1, 186664), Q(1, 311296)),
    ((10, 4, Q(3, 4)), Q(13, 128), Q(3, 28), Q(3, 28)),
    ((8, 6, Q(2, 3)), Q(31, 729), Q(1, 19), Q(1, 19)),
)
# (n, d, a) with k=n-d, p=a/(1+a).
ANALYTIC = ((12, 4, Q(1, 3)), (9, 2, Q(2, 5)), (23, 7, Q(3, 4)),
            (41, 23, Q(1, 5)), (68, 32, Q(1, 2)), (31, 9, Q(9, 10)))


def binom(n, p):
    return [comb(n, j) * p**j * (1-p)**(n-j) for j in range(n+1)]


def tail(d, j, p):
    return sum(binom(d+2*j, 1-p)[:j+1])


def paired(n, k):
    """A leading 0 when k is odd, then disjoint pairs in [0,n-1]."""
    m, b = divmod(k, 2)
    for z in combinations(range(b, n-m), m):
        yield (0,)*b + tuple(x+i+h for i, x in enumerate(z) for h in (0, 1))


def evaluate(coeff, x):
    return prod(x-a for a in coeff)


def lagrange_weights(n, supp, mass):
    for t in supp:
        other = tuple(a for a in supp if a != t)
        num = sum(w*evaluate(other, x) for x, w in enumerate(mass))
        yield num/evaluate(other, t)


def optimum(n, k, p):
    base = binom(n, p)
    def objective(z):
        f = [evaluate(z, i) for i in range(n+1)]
        assert min(f) >= 0 and f[-1] > 0 and f.count(0) == k
        return sum(w*t for w, t in zip(base, f))/f[-1]
    candidates = [(objective(z), z) for z in paired(n, k)]
    assert len(candidates) == comb(n-k//2-k%2, k//2)
    best, z = min(candidates)
    supp = z+(n,)
    law = list(lagrange_weights(n, supp, base))
    assert min(law) >= 0 and law[-1] == best
    for j in range(k+1):
        assert sum(w*comb(x, j) for x, w in zip(supp, law)) == comb(n, j)*p**j
    return best, len(candidates), tuple(law)


def envelope(n, k, p):
    m, d, q = k//2, n-k, 1-p
    values = [tail(d, j, p) for j in range(m+1)]
    for j in range(m):
        point = binom(d+2*j, q)[j]
        assert values[j+1]-values[j] == q*point*(p*(d+j)/(j+1)-q)
    # A nonpositive increment may be a tie. d=0 is dealt with separately.
    opt = 0 if d == 0 else next((j for j in range(m) if p*(d+j) <= q*(j+1)), m)
    assert values[opt] == max(values)
    return p**n/values[-1], p**n/values[opt]


def check_lp():
    table = {}
    total = strict = 0
    for n in range(1, 13):
        for p in BIASES:
            for k in range(n+1):
                best, count, _ = optimum(n, k, p)
                upper, cond = envelope(n, k, p)
                assert p**n <= best <= cond <= upper
                assert cond <= 512 * best
                if k % 2:
                    reduced = table[n-1, k-1, p][0] if n > 1 else Q(1)
                    assert best == p * reduced
                total += count
                strict += int(cond < upper)
                table[n, k, p] = best, upper, cond
    for args, b, u, c in WITNESSES:
        if args not in table:
            assert optimum(*args)[0] == b and envelope(*args) == (u, c)
        else:
            assert table[args] == (b, u, c)
    # The explicit attainment certificate in Appendix B.
    n, k, p = 12, 8, Q(1, 4)
    support = (0, 1, 2, 3, 4, 5, 7, 8, 12)
    weights = (20115, 88560, 131472, 213840, 66825, 118800, 14256, 1485, 7)
    law = tuple(Q(w, 655360) for w in weights)
    assert law == tuple(lagrange_weights(n, support, binom(n, p)))
    assert law[-1] == table[n, k, p][0]
    for j in range(k+1):
        assert sum(w*comb(x, j) for x, w in zip(support, law)) == comb(n, j)*p**j
    return len(table), total, strict


def K(n, j, x, p):
    """[z^j] (1+qz)^x (1-pz)^(n-x) at an integer in the grid."""
    return sum(comb(x, i)*comb(n-x, j-i)*(1-p)**i*(-p)**(j-i)
               for i in range(j+1))


def gram_controls():
    cases = entries = pivots = 0
    for n in (6, 12, 21, 30):
        for p in BIASES:
            q = 1-p
            m = int(n*min(p, q))  # exact floor of a nonnegative Fraction
            w = binom(n, p)
            h = [comb(n, j)*(p*q)**j for j in range(m+1)]
            z = [comb(n, j)*q**j for j in range(m+1)]
            kernel = sum(v*v/t for v, t in zip(z, h))
            assert 1/kernel == p**n/tail(n-2*m, m, p)
            poly = [[K(n+1, j, x, p) for x in range(n+2)] for j in range(m+1)]
            for j in range(m+1):
                r = Q(j, n+1-j)
                assert poly[j][-1] == z[j]*(1+r)
                assert poly[j][-2] == z[j]*(1-r*p/q)
            G = []
            for i, f in enumerate(poly):
                row = []
                for j, g in enumerate(poly):
                    cross = sum(t*(f[x]*g[x+1]+g[x]*f[x+1])/2
                                for x, t in enumerate(w))
                    exact = Q(0)
                    if i == j:
                        exact = h[i]-(p*q*h[i-1] if i else 0)
                    if abs(i-j) == 1:
                        exact = (q-p)*h[min(i, j)]/2
                    assert cross == exact
                    endpoint = (f[-2]*g[-1]+g[-2]*f[-1])/2
                    row.append(512 * kernel * cross - endpoint)
                    entries += 1
                G.append(row)
            # A matrix test for all real vectors. The cutoff 1/1024 also
            # probes below the proof's large-e threshold of 1/4.
            e = 1-Q(m, n+1-m)*p/q
            if e**2 * (n+1)*q >= Q(1, 1024):
                for i in range(m+1):
                    assert G[i][i] > 0
                    pivots += 1
                    for j in range(i+1, m+1):
                        for l in range(i+1, m+1):
                            G[j][l] -= G[i][j]*G[i][l]/G[i][i]
            cases += 1
    return cases, entries, pivots


def rat_poly(n, d, a):
    """Taylor coefficients from (1-z^2)(z-a)^(d-2)/(1-az)^d."""
    num = [comb(d-2, i)*(-a)**(d-2-i) for i in range(d-1)]
    b = [Q(0)]*(d+1)
    for i, c in enumerate(num):
        b[i] += c
        b[i+2] -= c
    coeff = [sum(b[i]*comb(d-1+t-i, d-1)*a**(t-i)
                 for i in range(min(d, t)+1)) for t in range(n+1)]
    # Division removes the value at infinity. This changes only t=0.
    coeff[0] -= b[d]/(-a)**d
    vals = [(-1)**d*c/a**t for t, c in enumerate(coeff)]
    assert vals[0] == a**(-d)+a**(d-2)
    diffs = vals
    for i in range(d):
        assert any(diffs)
        diffs = [v-u for u, v in zip(diffs, diffs[1:])]
    assert not any(diffs)
    return vals


def perturb(mutate):
    moments = 0
    endpoint = None
    for case, (n, d, a) in enumerate(ANALYTIC):
        k, p = n-d, a/(1+a)
        values = rat_poly(n, d, a)
        if case == 0 and mutate:
            # Keep the endpoint polynomial value and nonnegative probabilities.
            # Introduce one degree-d term. The first failure must be moment k.
            values = [v+t**d for t, v in enumerate(values)]
        norm = max(abs(v)*a**t for t, v in enumerate(values) if t)
        law = [comb(n, t)*p**n*(a**(-t)+(-1)**t*v/norm)
               for t, v in enumerate(values)]
        assert norm > 0 and min(law) >= 0 and law[0] > p**n
        for j in range(k+1):
            error = sum(v*comb(t, j) for t, v in enumerate(law))-comb(n, j)*(1-p)**j
            if case == 0 and mutate and j == k:
                assert error == (-1)**n * p**n * factorial(n) / (norm*factorial(k))
            assert error == 0, f"BLA-{case+1}: moment {j} residual {error}"
            moments += 1
        assert law[0] <= envelope(n, k, p)[1]
        if case == 0:
            endpoint = (norm, law[0])
            assert law[0] <= WITNESSES[3][1]
    return len(ANALYTIC), moments, endpoint


def root_shift():
    count = 0
    answer = []
    for n, m, p in ((25, 1, Q(1, 2)), (40, 2, Q(1, 3)), (24, 3, Q(1, 2))):
        w = binom(n, p)
        ratios = []
        # PYY (4.1) also permits a pair ending at n.
        for z in paired(n+1, 2*m):
            roots = z[1::2]
            h = [evaluate(roots, i) for i in range(n+2)]
            fg = sum(v*h[i]*h[i+1] for i, v in enumerate(w))
            gg = sum(v*h[i+1]**2 for i, v in enumerate(w))
            assert fg > 0
            # Independently evaluate the ordinary derivative identity.
            for i in range(n+1):
                first = [evaluate(roots[:j]+roots[j+1:], i) for j in range(m)]
                second = sum(evaluate(tuple(roots[j] for j in range(m) if j not in pair), i)
                             for pair in combinations(range(m), 2))
                assert sum(v*v for v in first) == sum(first)**2-2*h[i]*second
            ratios.append((gg/fg, roots))
            count += 1
        answer.append(max(ratios))
    return count, tuple(answer)


def sets(n, d):
    """Strictly increasing positive nodes with t_i congruent to i mod 2."""
    for v in combinations(range((n-d)//2+d), d):
        yield tuple(2*x-i+1 for i, x in enumerate(v))


def cost(t, a):
    return 1+sum(a**(-x)*prod(Q(y, abs(y-x)) for y in t if y != x) for x in t)


def H(t, a, x):
    return sum((-1)**(y+1)*a**(-y)*prod(Q(x-z, y-z) for z in t if z != y)
               for y in t)


PLATEAUS = (
    ((1, 2, 3, 6), 9, Q(896, 5), Q(256)),
    ((1, 2, 3, 4, 5, 10), 15, Q(45056, 21), Q(16384, 7)),
    ((1, 2, 3, 4, 5, 6, 9, 14), 20, Q(14467072, 715), Q(229376, 11)),
    ((1, 2, 3, 4, 5, 6, 7, 10, 15), 23, Q(10289152, 143), Q(7798784, 99)),
)


def plateau_controls():
    a = Q(1, 3)
    earlier = finite = reflected = 0
    for t, b, exact, before in PLATEAUS:
        d = len(t)
        assert 0 < t[0] and all(y % 2 == i % 2 for i, y in enumerate(t, 1))
        assert all(x < y for x, y in zip(t, t[1:]))
        assert cost(t, a) == 1+H(t, a, 0) == exact < before
        # H is a polynomial of degree < d. Its one-sided constraints certify
        # a primal attaining the given value at EVERY length >= max(t).
        for x in range(1, b):
            assert 1+(-a)**x*H(t, a, x) >= 0
            finite += 1
        # Bound each Lagrange numerator by x^(d-1) for x >= b.
        size = sum(a**(-x)/prod(abs(x-y) for y in t if y != x) for x in t)
        assert b > t[-1] and a**b*b**(d-1)*size <= 1
        assert a*Q(b+1, b)**(d-1) < 1
        prev = [cost(z, a) for z in sets(t[-1]-1, d)]
        assert min(prev) == before
        earlier += len(prev)
        # Even independence order. Compare the reflected optimum by direct
        # minimization over every parity-admissible tuple at that length.
        n = t[-1]+4
        image = tuple(n+1-x for x in reversed(t))
        vals = [cost(z, 1/a) for z in sets(n, d)]
        assert min(vals) == cost(image, 1/a)
        reflected += len(vals)
    return len(PLATEAUS), earlier, finite, reflected


def product(f, g):
    h = [Q(0)]*(len(f)+len(g)-1)
    for i, u in enumerate(f):
        for j, v in enumerate(g):
            h[i+j] += u*v
    return h


def power(f, k):
    ans = [Q(1)]
    for _ in range(k):
        ans = product(ans, f)
    return ans


def arcsine_integral(center, radius_sq, k, stop):
    # Average (center(s)+radius(s)*cos(theta))^k, then integrate from 0 to stop.
    ans = Q(0)
    for j in range(k//2+1):
        weight = Q(comb(k, 2*j)*comb(2*j, j), 4**j)
        poly = product(power(center, k-2*j), power(radius_sq, j))
        ans += weight*sum(u*stop**i/i for i, u in enumerate(poly, 1))
    return ans


def contact_moments():
    count = 0
    for p in (Q(1, 9), Q(1, 4), Q(1, 3), Q(9, 20)):
        q = 1-p
        a = p/q
        delta = q-p
        A = (1+a*a)/(1-a*a)
        R = 2*a/(1-a*a)
        assert (A-R, A+R) == (delta, 1/delta)
        for k in range(13):
            occupied = 2*arcsine_integral([q, p-q], [0, 4*p*q, -4*p*q], k, p)
            omitted = delta**(k+1)*arcsine_integral([0, A], [0, 0, R*R], k, Q(1))
            assert occupied+omitted == Q(1, k+1)
            count += 1
    return count


def gap_controls():
    patterns = erased = 0
    max_cost = Q(0)
    for n in range(1, 12):
        for k in range(n+1):
            for z in paired(n, k):
                offset = next(i for i in range(n+1) if i not in z)
                s = n-offset
                root = tuple(i-offset for i in z if i >= offset)
                assert len(root) % 2 == 0 and 0 not in root and s not in root
                nz = [i for i in range(s+1) if i not in root]
                center = tuple(Q(2*a+1, 2) for a in root[::2])
                harmon = sum((Q(1, j) for j in range(1, s+1)), Q(0))
                for p in (Q(1, 4), Q(1, 2), Q(3, 4)):
                    w = binom(s, p)
                    f = [v*evaluate(root, i) for i, v in enumerate(w)]
                    g = [v*evaluate(center, i)**2 for i, v in enumerate(w)]
                    assert all(f[i] <= g[i] < 2*f[i] for i in nz)
                    for left, right in zip(nz, nz[1:]):
                        for i in range(left+1, right):
                            assert 2*g[i] <= f[left]/(i-left)+f[right]/(right-i)
                            erased += 1
                    assert sum(g) <= (2+harmon)*sum(f)
                    max_cost = max(max_cost, sum(g)/sum(f))
                    orig = sum(v*evaluate(z, i) for i, v in enumerate(binom(n, p)))
                    assert orig/evaluate(z, n) == p**offset*sum(f)/evaluate(root, s)
                    patterns += 1
    return patterns, erased, max_cost


def threshold():
    # The binomial midpoint lies in the small-e proof branch here.
    n = 4096
    m = n//2
    e = Q(1, m+1)
    assert e**2 * Q(n+1, 2) < Q(1, 1024)
    mass = 1
    acc = 1
    for i in range(1, m+1):
        mass, rem = divmod(mass * (n+1-i), i)
        assert rem == 0
        acc += mass
    assert 2*acc == 2**n + comb(n, m)
    assert Q(1, 4) <= Q(acc, 2**n) <= 1
    # One exact, sizable separation on the other side of the transition.
    n, k, p = 96, 72, Q(1, 4)
    base, cond = envelope(n, k, p)
    assert base > 50*cond
    return base/cond


EXACT_RATIO = Q(1665379419730935313304351282221379393907851264,
                29856245918847454546146086870163796027836413)
EXPECTED = {
    "GAPS": (1821, 6480, Q(16369, 8064)),
    "PLATEAU": (4, 108, 63, 3534),
    "EDGE-MOM": 52,
    "LP": (630, 6888, 182),
    "GRAM": (28, 1180, 152),
    "BLA": (6, 113, (Q(290, 243), Q(125, 30408704))),
    "SHIFT": (2306, ((Q(5, 4), (11,)), (Q(683, 500), (9, 15)),
                      (Q(180, 103), (7, 11, 15)))),
}



def integral_minimum(n, k, p):
    """Evaluate every normalized paired product using integer binomial sums."""
    u, v = p.numerator, p.denominator
    w = [comb(n, i)*u**i*(v-u)**(n-i) for i in range(n+1)]
    assert sum(w) == v**n
    best, count = None, 0
    for z in paired(n, k):
        f = [evaluate(z, x) for x in range(n+1)]
        assert f[-1] > 0 and min(f) >= 0
        ratio = Q(sum(a*b for a, b in zip(w, f)), f[-1]*u**n)
        if best is None or ratio < best:
            best = ratio
        count += 1
    assert count == comb(n-k//2-k%2, k//2)
    return best, count


def conditioning():
    triples = products = ties = below = strict = 0
    grid = {Q(i, r) for r in range(2, 11) for i in range(1, r)}
    for d in range(1, 13):
        cap = (16-d)//2
        special = {Q(i, d+2*i-1) for i in range(1, cap+1)}
        for p in sorted(grid | special):
            R, F = [], []
            for m in range(cap+1):
                n = d+2*m
                value, count = integral_minimum(n, 2*m, p)
                products += count
                triples += 1
                R.append(value)
                F.append(tail(d, m, p))
                peak = max(F)
                indices = [j for j, f in enumerate(F) if f == peak]
                assert all(R[j] == value for j in indices)
                assert 1 <= value and 1 <= 512*value*peak <= 512
                if m:
                    assert R[m] <= R[m-1]
                    assert (F[m] <= F[m-1]) == (m >= (n-1)*p)
                    if F[m] <= F[m-1]:
                        assert R[m] == R[m-1]
                ties += len(indices) > 1
                below += indices[-1] < m
                strict += value*peak < 1
            if (d, p) == (4, Q(1, 4)):
                assert R == [Q(256)] + [Q(896, 5)]*cap
            if 2*p < 1:
                theta = (d-1)*p/(1-2*p)
                first = max(0, -(-theta.numerator//theta.denominator)-1)
                assert F.index(max(F)) == min(first, cap)
                assert (d+2*first)*(1-2*p) < d
    return triples, products, ties, below, strict


def extreme_bias():
    tiny = Q(1, 10**6+3)
    half = Q(1, 2)
    biases = (tiny, Q(1, 101), half-tiny, half+tiny, Q(100, 101), 1-tiny)
    triples = products = 0
    worst = Q(1)
    for p in biases:
        reduced = {}
        for n in range(15):
            for k in range(n+1):
                value, count = integral_minimum(n, k, p)
                products += count
                triples += 1
                reduced[n, k] = value
                if k % 2:
                    assert value == reduced[n-1, k-1]
                if k == 0:
                    assert value*p**n == 1
                if k == n:
                    assert value == 1
                B, U = envelope(n, k, p)
                M = value*p**n
                assert p**n <= M <= U <= B and U <= 512*M
                worst = max(worst, U/M)
    return triples, products, worst


def fair_bias():
    rows, triples, products = {}, 0, 0
    for n in range(21):
        row = []
        for r in range(n//2+1):
            value, count = integral_minimum(n, 2*r, Q(1, 2))
            triples += 1
            products += count
            size = sum(comb(n, i) for i in range(r+1))
            ratio = value*size/2**n
            assert Q(1, 4) <= ratio <= 1
            assert ratio == 1 or r > 0
            if n == 2*r:
                assert value == 1
            row.append(ratio)
        rows[n] = tuple(row)
    least = min((v, n, r) for n, row in rows.items() for r, v in enumerate(row))
    return (triples, products, least), rows


def strip():
    """Test the small-e likelihood comparison and the large-e split exactly."""
    from math import isqrt
    central = away = 0
    for n in (2, 3, 6, 12, 20, 50, 100, 199):
        for p in BIASES + (Q(49, 100), Q(51, 100), Q(99, 100)):
            q = 1-p
            N, lam = n+1, (n+1)*q
            for m in range(1, int(n*min(p, q))+1):
                e = 1-Q(m, N-m)*p/q
                assert 0 < e <= 1 and lam >= 1
                if 4*e**2*lam >= 1:
                    away += 1
                    continue
                central += 1
                gap = n*q-m
                assert gap**2/(n*p*q) <= Q(3, 8)
                assert m == lam*(1-e)/(1-e*q)
                length = isqrt(m)//2
                assert length*gap/(m*p) <= Q(1, 2)
                old, new = binom(n, Q(m, n)), binom(n, q)
                assert 64*m*old[m]**2 >= 1
                for i in range(m-length, m+1):
                    assert 4*old[i] >= old[m] and 3*new[i] >= old[i]
                assert sum(old[m-length:m+1]) >= Q(1, 64)
                F = sum(new[:m+1])
                assert F >= Q(1, 192)
    return central, away


WORST_EXTREME = Q(
    13312465927521354214900067714600580862720476064783329466171025261323127745851915670503186060288,
    10419358438149410430778490368151732570998147829060108873990283269253401843701295420962920299899)
EXPECTED.update({
    "REDUCE": (2145, 135278, 145, 487, 1361),
    "EXTREME": (720, 15492, WORST_EXTREME),
    "FAIR": (121, 28656, (Q(308333, 524288), 20, 10)),
    "STRIP": (37, 1062),
    "EDGE": EXACT_RATIO,
})
FAIR_ROWS = {
    0: "1",
    4: "1 5/6 11/16",
    8: "1 9/10 37/40 93/112 163/256",
    12: "1 13/14 869/960 299/378 2779/3520 2379/2816 1255/2048",
    16: "1 17/18 137/154 25789/28512 5873/6400 2805/3328 163823/207360 26333/30720 39203/65536",
    20: ("1 21/22 2321/2496 193/220 26333/29952 971075/1244672 15115/19584 "
         "793385/905216 1451725/1867776 1079775/1245184 308333/524288"),
}


def main():
    if sys.argv[1:] not in ([], ["--mutate"]):
        print("usage: python -B verify_certificates.py [--mutate]", file=sys.stderr)
        return 2
    checks = {"BLA": perturb("--mutate" in sys.argv), "LP": check_lp(),
              "GRAM": gram_controls(), "SHIFT": root_shift(),
              "PLATEAU": plateau_controls(), "EDGE-MOM": contact_moments(),
              "GAPS": gap_controls(), "EDGE": threshold(),
              "REDUCE": conditioning(), "EXTREME": extreme_bias(), "STRIP": strip()}
    checks["FAIR"], rows = fair_bias()
    assert checks.keys() == EXPECTED.keys()
    for name, wanted in EXPECTED.items():
        assert checks[name] == wanted, f"{name} expected {wanted}, got {checks[name]}"
    for n, row in FAIR_ROWS.items():
        assert rows[n] == tuple(map(Q, row.split())), f"FAIR n={n}"
    print("LP: n=1..12, 630 triples, 6888 dual polynomials, 182 strict improvements")
    for (n, k, p), b, u, c in WITNESSES:
        print(f"LP-{n}-{k}: p={p} M={b} B={u} U={c}")
    print("GRAM: 28 forms, 1180 entries, 152 positive rational pivots")
    print("BLA: 6 laws, 113 moments, first norm=290/243, first w0=125/30408704")
    print("SHIFT: 2306 patterns, max ratios 5/4, 683/500, 180/103")
    print("PLATEAU: 4 certificates, 108 earlier tuples, 63 signs, 3534 reflected tuples")
    print("PLATEAU: p=1/4, (d,N_d)=(4,6),(6,10),(8,14),(9,15)")
    print("EDGE-MOM: 52 contact moments at 4 biases, orders 0..12")
    print("GAPS: 1821 patterns, 6480 erased sites, max cost 16369/8064")
    print(f"EDGE: n=4096 midpoint, n=96 k=72 p=1/4 B/U={checks['EDGE']}")
    print("REDUCE: 2145 triples, 135278 products, 145 ties, 487 max J<m, 1361 M<U")
    print("REDUCE: d=4 p=1/4 R_4=256, R_6=...=R_16=896/5")
    print(f"EXTREME: 720 triples, 15492 products, largest U/M={checks['EXTREME'][2]}")
    print("STRIP: 37 central cases F>=1/192, 1062 outside")
    print("FAIR: 121 pairs, 28656 products, minimum M*M_r=308333/524288 at n=20 r=10")
    print("FAIR: M*M_r by increasing r from 0 through floor(n/2)")
    for n in FAIR_ROWS:
        print(f"n={n:2d}", *rows[n])
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError as error:
        print(f"certificate failed: {error or 'assertion failed'}", file=sys.stderr)
        sys.exit(1)
