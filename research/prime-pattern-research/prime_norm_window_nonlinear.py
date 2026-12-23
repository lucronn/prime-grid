"""Small polynomial panels, exact upper-sieve identities and physical bounds."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, gcd, lcm, prod

from flint import arb, ctx, fmpz

from prime_norm_prefix import H as E
from prime_norm_window_addresses import near_step


K_MIN = 117_522_239
K_MAX = 117_698_471
SAFETY = 100


def ceil_log(n):
    return (n-1).bit_length()


def cancellation(bits, degree):
    q = degree.bit_length()-1
    return max(0, (bits-q-2+degree-1)//degree)


def related_level(degree, tests):
    saving = min(K_MIN//2, cancellation(K_MIN, degree)-ceil_log(degree-1))
    return (saving-28*tests-30-SAFETY)//2


def unrestricted_level(degree, tests, adaptive):
    """Choose the largest integer log level passing both error budgets."""
    q = degree.bit_length()-1
    width = ceil_log(8*tests+2)+(tests if adaptive else 0)
    base = degree*(28*tests+28+SAFETY+ceil_log(degree-1))+q+1
    z = (K_MIN-base-(tests+1)*(width+SAFETY))//(2*degree+2*(tests+1))
    v = base+2*degree*z
    runs = (K_MIN-v)//(tests+1)
    assert cancellation(v+1, degree)-ceil_log(degree-1) >= 2*z+28*tests+28+SAFETY
    assert runs >= 2*z+width+SAFETY
    assert (K_MIN-v-2*degree)//(tests+1) < 2*(z+1)+width+SAFETY
    return z, v, runs


def adaptive_level(degree, tests, transfer=64):
    """Transfer a roughness indicator, then price the lifted adaptive path."""
    rank = tests+1
    q = degree.bit_length()-1
    base = degree*(28*tests+28+SAFETY+ceil_log(degree-1))+q+1
    overhead = 4+4*ceil_log(rank)+SAFETY
    room = K_MIN-base-tests-1-SAFETY
    z = min(8192, (room-rank*(overhead+SAFETY))//(transfer*degree+2*rank))
    v = base+transfer*degree*z
    length = 2*z+SAFETY
    assert cancellation(v+1, degree)-ceil_log(degree-1) >= transfer*z+28*tests+28+SAFETY
    assert tests+1+rank*(length+overhead)-(K_MIN-v) <= -SAFETY
    return z, v, length


def prices():
    with ctx.workprec(160):
        ln2 = arb(2).log()
        assert 2+K_MAX*ln2 < 2**27
        baseline = 1/(arb(".03240017180909")*(E-31)*ln2)-arb(2)**(-180)
        cutoff = 26*ln2
        ratio = arb("1.782")*cutoff*(1+1/(2*cutoff**2))
        ratio /= 1-arb(K_MAX)/(26*(2**26-1))
        assert ratio < arb("34.491")
        for degree, tests in ((2, 1_000_000), (3, 1_000_000), (16, 200_000),
                              (256, 12_000), (1024, 3000)):
            z = related_level(degree, tests)
            assert 0 < z < K_MIN//2
            cap = 1/(arb(".03240017066179")*z*ln2)+arb(2)**(-SAFETY)
            if degree == 2:
                assert cap < arb(".000003")
            print("related degree, tests, z, cap, ratio, insufficient", degree, tests, z,
                  float(cap), float(cap/baseline), int((1/(2*cap)).floor().unique_fmpz()))
        for degree, tests in ((2, 8192), (2, 16384), (3, 8192), (16, 8192),
                              (256, 4096), (1024, 2048)):
            adaptive = tests != 16384
            z, v, runs = unrestricted_level(degree, tests, adaptive)
            assert 0 < z < K_MIN//2 and 0 < v < K_MIN
            cap = arb("34.491")/(z*ln2)+2*arb(2)**(-SAFETY)
            assert 7*cap < arb(".50")
            print("free degree, tests, adaptive, z, v, run log, cap, ratio, seven",
                  degree, tests, adaptive, z, v, runs, float(cap),
                  float(cap/baseline), float(7*cap))
        upper = 8192*ln2
        product_bound = arb("1.782")*upper*(1+1/(2*upper**2))
        assert (arb(".03240017180909")*product_bound).log() < 6
        tail = arb(2)**25*(arb(6)**64/factorial(64)+arb(2)**(64*8192-K_MIN))
        assert tail < arb(2)**(-105)
        print("truncation tail", float(tail))
        delta = 1/(2*(25*ln2)**2)
        assert ((1+delta)/(1-delta)).log() < arb(".005")
        integral = sum(Q(5**i, i*factorial(i)) for i in range(1, 41))
        integral += 2*Q(5**41, 41*factorial(41))
        assert integral < 38
        assert 6+38+arb(".005")*(arb(5).exp()-1) < 45
        frontier = arb(2)**25*(arb(-95).exp()+arb(2)**(29*8192-K_MIN))
        assert frontier < arb(2)**(-110)
        print("product frontier", float(frontier))
        for degree, tests in ((2, 16_384), (2, 65_536), (3, 65_536),
                              (16, 49_152), (256, 8192), (1024, 2048), (1024, 3072)):
            z, v, length = adaptive_level(degree, tests)
            assert z > 0 and 0 < v < K_MIN
            cap = arb("34.491")/(z*ln2)+5*arb(2)**(-SAFETY)
            assert (7*cap < arb(".50")) == (tests != 3072)
            print("lattice degree, tests, z, v, log length, cap, 4, 5, 7",
                  degree, tests, z, v, length, *(float(k*cap) for k in (1, 4, 5, 7)))
            z, v, length = adaptive_level(degree, tests, 29)
            cap = arb("34.491")/(z*ln2)+5*arb(2)**(-SAFETY)
            assert 7*cap < arb(".50")
            print("product degree, tests, z, v, log length, cap, 4, 5, 7",
                  degree, tests, z, v, length, *(float(k*cap) for k in (1, 4, 5, 7)))
        for mode in ("related", "fixed", "adaptive", "lattice"):
            for target in (10, 100, 1000, 10_000, 111_000):
                lo, hi = 0, 2_200_000
                while hi-lo > 1:
                    mid = (hi+lo)//2
                    if mode == "related":
                        z = related_level(2, mid)
                        ratio = 1/arb(".03240017066179")
                    elif mode == "lattice":
                        z = adaptive_level(2, mid, 29)[0]
                        ratio = arb("34.491")
                    else:
                        z = unrestricted_level(2, mid, mode == "adaptive")[0]
                        ratio = arb("34.491")
                    if z > 0 and ratio/(z*ln2)+5*arb(2)**(-SAFETY) < target*baseline:
                        lo = mid
                    else:
                        hi = mid
                print("quadratic, target, last passing", mode, target, lo)


def valuation(n):
    return (n & -n).bit_length()-1 if n else 10**9


def shifted(poly, origin, stride):
    return tuple(stride**j*sum(comb(i, j)*poly[i]*origin**(i-j)
                               for i in range(j, len(poly))) for j in range(len(poly)))


def polynomial(poly, x):
    value = 0
    for c in reversed(poly):
        value = value*x+c
    return value


def derivative_controls():
    stats = Counter()
    for degree in (2, 3, 4, 5, 6, 8):
        for seed, twist in product(range(5), (-5, 0, 2, 9)):
            poly = [0, twist]+[(j+seed)**2 % 7-3 for j in range(2, degree+1)]
            poly[-1] |= 1
            deriv = [i*c for i, c in enumerate(poly) if i]
            for bits in (5, 8, 11):
                size = 1 << bits
                depth = cancellation(bits, degree)
                if not depth:
                    continue
                lost = 0
                for x0 in range(1 << depth):
                    parent = shifted(deriv, x0 % (1 << (depth-1)), 1 << (depth-1))
                    nu = min(map(valuation, parent))
                    beta = x0 >> (depth-1)
                    if polynomial(parent, beta) % (2 << nu) == 0:
                        lost += 1
                        continue
                    child = shifted(deriv, x0, 1 << depth)
                    assert valuation(child[0]) == nu and min(map(valuation, child[1:])) > nu
                    exponent = bits-nu-1
                    assert exponent >= depth+1
                    for x in range(x0, size, 1 << depth):
                        diff = polynomial(poly, x+(1 << exponent))-polynomial(poly, x)
                        assert diff % size == size//2
                        stats["opposite terms"] += 1
                assert lost <= degree-1
                stats["complete phases"] += 1
                stats["exception classes"] += lost
    for degree in (3, 16, 256, 1024):
        for bits in (degree, 2*degree, 3*degree):
            for j in range(bits//degree):
                ell = bits-j*degree
                dyadic = 1 << ell
                delta = 1 << (ell-valuation(degree)-1)
                for odd in (1, 3, 5, 17, 31):
                    assert (pow(odd+delta, degree, dyadic)-pow(odd, degree, dyadic)) % dyadic == dyadic//2
                    stats["sharp shifts"] += 1
    print("dyadic stationary phases", dict(stats))


def weights(limit, primes, step):
    allowed = [p for p in primes if step % p]
    factors = {prod(row): row for k in range(len(allowed)+1)
               for row in combinations(allowed, k) if prod(row) <= limit}
    phi = {d: prod(p-1 for p in row) for d, row in factors.items()}
    g = sum(Q(1, v) for v in phi.values())
    coeff = {}
    for d, row in factors.items():
        partial = sum(Q(1, phi[b]) for b in factors if d*b <= limit and gcd(d, b) == 1)
        coeff[d] = (-1)**len(row)*Q(d, phi[d])*partial/g
        assert abs(coeff[d]) <= 1 and gcd(step, d) == 1
    assert coeff[1] == 1
    for r, row in factors.items():
        assert sum(c/d for d, c in coeff.items() if d % r == 0) == (-1)**len(row)/(g*phi[r])
    expanded = Counter()
    for d, e in product(coeff, repeat=2):
        expanded[lcm(d, e)] += coeff[d]*coeff[e]
    assert sum(c/l for l, c in expanded.items()) == 1/g
    return g, coeff, expanded


def sieve_controls():
    stats = Counter()
    for level in (7, 15, 35, 77):
        primes = [n for n in range(3, level+1) if fmpz(n).is_prime() and n > 3]
        # Only include the first five eligible primes in the larger toy sieves.
        primes = primes[:5]
        for step in (1, 5, 7, 13, 35, 55):
            g, coeff, expanded = weights(level, primes, step)
            for offset in (125, 127, 133):
                raw = [offset+96*step*i for i in range(81)]
                counts = Counter()
                total = 0
                for number in raw:
                    square = sum(c for d, c in coeff.items() if number % d == 0)**2
                    assert square >= int(fmpz(number).is_prime())
                    assert square == sum(c for l, c in expanded.items() if number % l == 0)
                    total += square
                    counts.update(l for l in expanded if number % l == 0)
                    stats["labels"] += 1
                assert all(abs(counts[l]-Q(len(raw), l)) < 1 for l in expanded)
                assert abs(total-len(raw)/g) <= len(coeff)**2
                if 5 in primes and step % 5 == 0:
                    stats["unremoved step failure"] += abs(sum(x % 5 == 0 for x in raw)-Q(len(raw), 5)) > 1
                stats["progressions"] += 1
    assert stats["unremoved step failure"]
    print("sieve", dict(stats))



def tree(bits, degree, seed, path):
    """The second test can depend on the first response."""
    size = 1 << bits
    left = (seed+1, 3*seed-1, 1)+(2,)*(degree-2)
    right = (1-seed, -seed-5*path, 3-2*path)+(-1,)*(degree-2)
    if seed == 2 and bits == 8:
        left = (3, 13, 1)
        right = (-1, 26+path, 3-2*path)
    return [(left, size//2+1), (right, size//2-path)]


def leaf_hit(conditions, leaf, a, powers, size):
    for i, (poly, threshold) in enumerate(conditions):
        value = poly[0]+a*poly[1]+sum(c*x for c, x in zip(poly[2:], powers))
        if int(value % size >= threshold) != (leaf >> i) & 1:
            return False
    return True


def retained_projection(conditions, leaf, a, cut, size):
    """Exact surviving Fourier terms as signed coefficients of a primitive root."""
    half = size//2
    count = [0]*half
    (left, lo), (right, hi) = conditions
    row = range(lo, size) if leaf & 1 else range(lo)
    col = range(hi, size) if leaf & 2 else range(hi)
    f, g = polynomial(left, a), polynomial(right, a)
    for u, v in product(range(size), repeat=2):
        if any((u*c+v*d)*cut % size for c, d in zip(left[2:], right[2:])):
            continue
        for x, y in product(row, col):
            exponent = (u*(f-x)+v*(g-y)) % size
            count[exponent % half] += 1 if exponent < half else -1
    assert not any(count[1:])
    return Q(count[0], size**2)


def surrogate_controls():
    stats = Counter()
    _, coeff, expanded = weights(7, (5, 7), 1)
    for bits, degree, seed in product((3, 4), (2, 3), (1, 3)):
        size = 1 << bits
        cut = size//4
        slope = size//2+1
        for a in range(size):
            natural = tuple(pow(a, i, size) for i in range(2, degree+1))
            substitutes = [tuple(t % cut+cut*y for t, y in zip(natural, tape))
                           for tape in product(range(size//cut), repeat=degree-1)]
            natural_mass = 0
            randomized_mass = Counter()
            for leaf in range(4):
                tests = tree(bits, degree, seed, leaf & 1)
                true_hit = leaf_hit(tests, leaf, a, natural, size)
                natural_mass += true_hit
                hits = [leaf_hit(tests, leaf, a, powers, size) for powers in substitutes]
                projected = retained_projection(tests, leaf, a, cut, size)
                assert projected == Q(sum(hits), len(hits))
                randomized_mass.update(i for i, hit in enumerate(hits) if hit)
                marginals = [sum(leaf_hit([tests[i]], leaf >> i, a, powers, size)
                                 for powers in substitutes) for i in range(2)]
                stats["redraw failures"] += prod(marginals) != sum(hits)*len(hits)
                x = (a+slope*leaf) % size
                label = 127+96*x
                stats["true primes"] += true_hit and bool(fmpz(label).is_prime())
                square = sum(c for d, c in coeff.items() if label % d == 0)**2
                assert projected*square == Q(sum(hits), len(hits))*sum(
                    c for d, c in expanded.items() if label % d == 0)
                stats["leaf projections"] += 1
                stats["tape inputs"] += len(hits)
            assert natural_mass == 1 and randomized_mass == Counter(range(len(substitutes)))
    assert stats["redraw failures"]
    print("shared nonlinear powers", dict(stats))


def run_controls():
    stats = Counter()
    for bits, seed, adaptive in product((7, 8, 9), (0, 1, 2), (False, True)):
        size, cut = 1 << bits, 4
        length = size//cut
        scale = 1 << ((bits-2)//3)
        slope = 13
        by_leaf = [tree(bits, 2, seed, (leaf & 1) if adaptive else 0) for leaf in range(4)]
        plans = []
        for leaf, conditions in enumerate(by_leaf):
            slopes = [(poly[1]*cut, 0, size, 1) for poly, _ in conditions]
            d = near_step(slopes, scale)
            assert d*scale <= length
            g, coeff, expanded = weights(7, (5, 7), d)
            plans.append((d, g, coeff, expanded))
        if not adaptive:
            assert len({p[0] for p in plans}) == 1
        for tape in (0, 1, length//2, length-1):
            pieces = 0
            total = 0
            for low in range(cut):
                powers = (low**2 % cut+cut*tape,)
                for leaf, conditions in enumerate(by_leaf):
                    d, g, coeff, expanded = plans[leaf]
                    for start in range(d):
                        previous = None
                        for y in range(start, length, d):
                            a = low+cut*y
                            if not leaf_hit(conditions, leaf, a, powers, size):
                                previous = None
                                continue
                            x = (a+slope*leaf) % size
                            if previous is None or x < previous:
                                pieces += 1
                                stats["wraps"] += previous is not None
                            else:
                                assert x-previous == cut*d
                            previous = x
                            label = 127+96*x
                            square = sum(c for k, c in coeff.items() if label % k == 0)**2
                            prime = int(fmpz(label).is_prime())
                            assert square >= prime
                            stats["selected primes"] += prime
                            stats["fixed slot primes"] += int(fmpz(127+96*a).is_prime())
                            total += 1
                            stats["step removal"] += gcd(d, 35) > 1
            assert total == size and pieces*scale <= 18*size*(4 if adaptive else 1)
            stats["pieces"] += pieces
            stats["slots"] += total
    assert stats["wraps"] and stats["step removal"]
    print("surrogate runs", dict(stats))



def alias_controls():
    # A pure linear combination whose values advance by just 1/J on the chosen residue.
    with ctx.workprec(160):
        d = 33_554_467
        assert fmpz(d).is_prime()
        size = 2**160
        inverse = pow(d, -1, size)
        length = (size-1)//d+1
        assert inverse*d % size == 1 and inverse % 2
        assert 6*length < size and length//2 > 4*2**80*(2+arb(size).log())
        print("linear alias, modulus, log J, guaranteed magnitude", d, 160, length//2)
    stats = Counter()
    for degree in (3, 4, 5):
        bits = 3*degree
        size = 1 << bits
        counts = Counter(pow(x, degree, size) for x in range(size))
        # A fourth power needs a separate low-conductor endpoint.
        if degree == 4:
            assert counts[1 << (bits-4)] != counts[(1 << (bits-4))+size//2]
            stats["exceptional fourth power"] += 1
            continue
        assert counts[0]-counts[size//2] == size//8
        assert all(counts[j] == counts[j+size//2] for j in range(1, size//2))
        stats["sharp complete sums"] += 1
    print("monomial endpoints", dict(stats))



def transfer_controls():
    stats = Counter()
    primes = (5, 7, 11, 13, 17, 19)
    for size in (16, 32, 64):
        # Use a complete progression with a planted many-factor endpoint.
        labels = [prod(primes)+96*x for x in range(size)]
        counts = [sum(n % p == 0 for p in primes) for n in labels]
        for order in (2, 4):
            upper = [sum((-1)**i*comb(r, i) for i in range(order+1)) for r in counts]
            ideal = [int(r == 0) for r in counts]
            for r, large, exact in zip(counts, upper, ideal):
                assert large-exact == (comb(r-1, order) if r else 0)
                assert 0 <= large-exact <= comb(r, order)
            for length in range(order+1):
                subsets = [prod(row) for row in combinations(primes, length)]
                assert sum(comb(r, length) for r in counts) == sum(
                    n % d == 0 for n in labels for d in subsets)
                assert all(abs(sum(n % d == 0 for n in labels)-Q(size, d)) < 1 for d in subsets)
                stats["squarefree products"] += len(subsets)
            bits = size.bit_length()-1
            for slope, tape in product(range(1, size, 2), range(size//4)):
                excess = 0
                for a in range(size):
                    powers = (a*a % 4+4*tape,)
                    leaf, = [j for j in range(4)
                             if leaf_hit(tree(bits, 2, 1, j & 1), j, a, powers, size)]
                    x = (a+slope*leaf) % size
                    excess += upper[x]-ideal[x]
                    stats["selected rough"] += ideal[x]
                    stats["selected inputs"] += 1
                assert excess <= 4*sum(comb(r, order) for r in counts)
                stats["strict excess"] += excess > 0
                stats["tapes"] += 1
    assert stats["strict excess"]
    print("Bonferroni transfer", dict(stats))



def frontier_controls():
    stats = Counter()
    primes = (5, 7, 11, 13, 17, 19, 23)
    for cutoff in (1, 7, 37, 120, 512, 4096):
        interior = {}
        frontier = {}

        def descend(available, divisor, sign):
            assert divisor not in frontier and divisor not in interior
            if divisor > cutoff:
                assert divisor <= cutoff*primes[-1]
                frontier[divisor] = (sign, available)
                return
            interior[divisor] = sign
            for i, p in enumerate(available):
                descend(available[:i], divisor*p, -sign)

        descend(primes, 1, 1)
        for length in range(len(primes)+1):
            for subset in combinations(primes, length):
                n = prod(subset)
                base = sum(c for d, c in interior.items() if n % d == 0)
                active = [(sign, row) for d, (sign, row) in frontier.items() if n % d == 0]
                exact = base+sum(sign for sign, row in active if all(n % p for p in row))
                assert exact == int(length == 0)
                upper = base+sum(sign > 0 for sign, _ in active)
                lower = base-sum(sign < 0 for sign, _ in active)
                assert lower <= exact <= upper and upper-lower == len(active)
                stats["strict upper"] += upper > exact
                stats["strict lower"] += lower < exact
                stats["overlaps"] += len(active) > 1
                stats["products"] += 1
        stats["first overshoots"] += len(frontier)
    assert stats["strict upper"] and stats["strict lower"] and stats["overlaps"]
    print("descending product frontier", dict(stats))



if __name__ == "__main__":
    prices()
    derivative_controls()
    alias_controls()
    sieve_controls()
    surrogate_controls()
    run_controls()
    transfer_controls()
    frontier_controls()

