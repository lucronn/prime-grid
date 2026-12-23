"""Exact character windows, shifted panel sums and a common polynomial draw."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import comb, gcd, lcm, prod

from flint import arb, ctx, fmpz, nmod_poly

from character import jacobi
from prime_norm_half_jump import positive, rank
from prime_norm_prefix import H as E


def window(n, i=12, j=13, m=30):
    return range(i*n//m+1, j*n//m+1)


def grid_bit(n, i, j, m):
    return (j*n//m-i*n//m) % 2


def direct():
    stats = Counter()
    for x in range(60):
        if gcd(x, 60) == 1:
            assert grid_bit(x, 12, 13, 30) == (jacobi(3, x) == -1)
    labels = sorted(set(range(7, 12_001, 60)) | {7**5, 43**3, 7*61**2, 67*11**2, 31*7**2})
    for n in labels:
        powers = fmpz(n).factor()
        half = sum(jacobi(a, n) for a in range(1, n//2+1))
        assert half % 2 == (len(powers) == 1)
        if n % 60 != 7:
            continue
        value = sum(jacobi(a, n) for a in window(n))
        assert len(window(n)) == (n+23)//30
        assert value % 2 == half % 2
        assert value % 2 == sum(gcd(a, n) == 1 for a in window(n)) % 2
        shifted = sum(gcd(a+1, n) == 1 for a in window(n)) % 2
        stats["wrong shift"] += shifted != value % 2
        stats["signed difference"] += value != half
        stats["labels"] += 1
        stats["marks"] += value % 2
        stats["powers"] += value % 2 and not fmpz(n).is_prime()
        if n % 8 == 7:
            short = sum(jacobi(a, n) for a in window(n, 3, 4, 12))
            assert short == half
            stats["signed twelfths"] += 1
    assert stats["wrong shift"] and stats["powers"]
    limit = 160_000
    norms = positive(limit)
    for n in range(127, limit+1, 480):
        factors = fmpz(n).factor()
        ordinary = prod(e+1 for p, e in factors)//2 % 2
        assert ordinary == norms[n] % 2
        exact = len(factors) == 1
        assert exact == (sum(gcd(a, n) == 1 for a in window(n)) % 2)
        if ordinary != exact:
            stats["extra norm"] += ordinary
            stats["extra power"] += exact
        stats["norm labels"] += 1
    print("character windows", dict(stats))


def units(m):
    return [x for x in range(1, m, 2) if gcd(x, m) == 1]


def grid_rows(m):
    modulus = 2*m
    two = modulus & -modulus
    assert (modulus//two) in (15, 105)
    c = next(x for x in range(two-1, modulus, two) if (x-2047) % (modulus//two) == 0)
    assert (c-127) % 240 == 0
    rows = units(modulus)
    square = {x*x % modulus for x in rows}
    least = {}
    for x in rows:
        if x not in least:
            for u in square:
                least[x*u % modulus] = x
    return c, [(x, c*x % modulus, least[x]) for x in rows]


def signature(i, m, rows):
    """One bit for toggling and one for square invariance per sample."""
    result = 0
    for x, cx, sx in rows:
        w = i*x//m
        result = (result << 2) | (((w ^ (i*cx//m)) & 1) << 1) | ((w ^ (i*sx//m)) & 1)
    return result


def grid_search():
    for m in (120, 840, 1680, 3360, 6720, 13440):
        c, rows = grid_rows(m)
        sample = rows[::max(1, len(rows)//64)][:64]
        target = 2*((1 << (2*len(sample)))-1)//3
        previous = defaultdict(list)
        pairs = []
        for j in range(m//2+1):
            key = signature(j, m, sample)
            for i in previous[key ^ target]:
                if j-i > m//30:
                    continue
                if all(grid_bit(x, i, j, m) == grid_bit(sx, i, j, m) != grid_bit(cx, i, j, m)
                       for x, cx, sx in rows):
                    pairs.append((j-i, i, j))
            previous[key].append(j)
        assert (m//30, 2*m//5, 13*m//30) in pairs
        print("grid, class, count, shortest", m, c, len(pairs), min(pairs))


def masks():
    m = 120
    c, rows = grid_rows(m)
    target = 2*((1 << (2*len(rows)))-1)//3
    edges = [signature(i, m, rows) for i in range(m//2+1)]
    cells = [x ^ y for x, y in zip(edges, edges[1:])]
    assert target not in cells
    lookup = defaultdict(list)
    for i, j in combinations(range(len(cells)), 2):
        lookup[cells[i] ^ cells[j]].append((i, j))
    assert target not in lookup and not any((target ^ x) in lookup for x in cells)
    solutions = [(i, j, k, l) for v, pairs in lookup.items() for i, j in pairs
                 for k, l in lookup.get(v ^ target, ()) if j < k]
    assert len(solutions) == 135
    xs = [x for x, _, _ in rows]
    nonlinear = 0
    for mask in solutions:
        values = {x: sum(grid_bit(x, i, i+1, m) for i in mask) % 2 for x in xs}
        nonlinear += any(values[x*y % (2*m)] != values[x] ^ values[y]
                         for x, y in product(xs, repeat=2))
    assert nonlinear
    squarefree = []
    for i in range(m//2):
        def bit(x):
            return grid_bit(x, i, i+1, m)
        if all(bit(x) != bit(c*pow(x, -1, 2*m) % (2*m)) for x in xs):
            squarefree.append(i)
            p = 11
            q = next(x for x in range(3127, 500_000, 3360) if fmpz(x).is_prime())
            assert p*p*q % 3360 == 2047
            assert (bit(p*p*q) ^ bit(p*q) ^ bit(p*p) ^ bit(p)) == 1
    assert squarefree == [4, 24, 35]
    print("four cells, nonadditive, squarefree only", len(solutions), nonlinear, squarefree)
    return solutions


@cache
def factors(n):
    return {int(p): int(e) for p, e in fmpz(n).factor()}


def radicals(n):
    primes = list(factors(n))
    return [prod(row) for size in range(len(primes)+1) for row in combinations(primes, size)]


def orders(n):
    return [prod(powers) for powers in product(*(
        [p**k for k in range(e+1)] for p, e in factors(n).items()))]


def ramanujan(n, k):
    return gcd(n, k) == n//prod(factors(n))


def mask_orders(solutions):
    stats = Counter()
    # A common integer period is needed only symbolically for this test.
    labels = (127, 367, 847, 2047)
    assert all(n % 240 == 127 for n in labels)
    period = lcm(*labels)
    for mask in solutions:
        def bit(x):
            return sum(grid_bit(x, i, i+1, 120) for i in mask) % 2
        total = 0
        for r in orders(period):
            support = sum(ramanujan(n, period//r) for n in labels) % 2
            rad = prod(factors(r))
            transform = sum(bit(period//r * d) for d in radicals(rad)) % 2
            if len(factors(r)) >= 2:
                stats["mixed raw"] += transform
                stats["mixed input"] += support
                assert not (transform and support)
            if support and transform:
                assert r in (127, 367)
                total += 1
            stats["orders"] += 1
        assert total == 2
    assert stats["mixed raw"] and stats["mixed input"]
    print("nonlinear conductors", dict(stats))


def integral_prefix(word):
    prefix = [0]
    for bit in word:
        prefix.append(prefix[-1]+bit)
    return prefix


def shifts():
    stats = Counter()
    for labels in ((7, 11), (49, 77), (77, 91, 143), (7, 67), (67, 127), (49, 121)):
        period = lcm(*labels)
        measure = [0]*period
        local = {}
        for n in labels:
            units_at_n = [int(gcd(x, n) == 1) for x in range(n)]
            local[n] = integral_prefix(units_at_n*2)
            for x, value in enumerate(units_at_n):
                measure[x*(period//n)] ^= value
        prefix = integral_prefix(measure*2)
        expected_rank = sum(sum(ramanujan(n, k) for n in labels) % 2 for k in range(period))
        assert expected_rank >= max(local[n][n] for n in labels)
        assert expected_rank >= max(period//n for n in labels)
        poly = nmod_poly([1]+[0]*(period-1)+[1], 2)
        for left, right, grid in ((0, 1, 2), (12, 13, 30)):
            lo, hi = left*period//grid, right*period//grid
            retained = sum(sum(ramanujan(n, k) for n in labels) % 2
                           for k in range(period) if k*(hi-lo) % period)
            if gcd(hi-lo, period) == 1:
                assert retained == expected_rank
            else:
                assert min(factors(period)) <= grid
                stats["small divisor"] += 1
            tape = []
            for s in range(period):
                bit = (prefix[s+hi+1]-prefix[s+lo+1]) % 2
                separate = 0
                for n in labels:
                    first = (s+lo)*n//period+1
                    last = (s+hi)*n//period+1
                    separate ^= (local[n][last]-local[n][first]) % 2
                assert separate == bit
                tape.append(bit)
                stats["shifts"] += 1
            actual_rank = period-poly.gcd(nmod_poly(tape, 2)).degree()
            assert actual_rank == retained
            if period < 600:
                packed = sum(bit << i for i, bit in enumerate(tape))
                mask = (1 << period)-1
                assert rank(((packed << j) | (packed >> (period-j))) & mask
                            for j in range(period)) == actual_rank
            collapsed = 0
            for r in orders(period):
                coefficient = sum(ramanujan(n, period//r) for n in labels) % 2
                kernel = sum(ramanujan(r, i) for i in range(lo+1, hi+1)) % 2
                if len(factors(r)) >= 2:
                    assert kernel == 0
                collapsed ^= coefficient*kernel
            assert collapsed == tape[0]
            stats["zero despite high rank"] += collapsed == 0 and actual_rank > period//2
            if grid == 2:
                assert all(tape[j] ^ tape[-j] == measure[j] for j in range(period))
                assert all(tape[j] ^ tape[j-1] == measure[(2*j-1) % period] ^ measure[2*j % period]
                           for j in range(period))
            stats["spectra"] += 1
    assert stats["zero despite high rank"] and stats["small divisor"]
    print("common shifts", dict(stats))



def valuation(x):
    return (x & -x).bit_length()-1


def address(coeff, x, size):
    y = 0
    for a in coeff[::-1]:
        y = (y*x+a) % size
    return y


def lift_checks():
    stats = Counter()
    size = 512
    for count in range(2, 7):
        for indices in combinations(range(10), count):
            pivots = [prod(i-j for j in indices if i != j) for i in indices]
            depth = max(map(valuation, pivots))+1
            assert depth < size.bit_length()-1
            for i, pivot in zip(indices, pivots):
                poly = [1]
                for j in indices:
                    if i != j:
                        poly = [a-j*b for a, b in zip([0]+poly, poly+[0])]
                v = valuation(pivot)
                scale = pow(pivot >> v, -1, size) << (depth-v)
                coeff = [(c*scale) % size for c in poly]
                assert all(x % 2 == 0 for x in coeff[1:])
                assert all(address(coeff, j, size) == ((i == j) << depth) for j in indices)
                if depth == v+1:
                    assert (scale//2*poly[-1]) % 2
                    stats["lost bit"] += 1
                stats["pivot lifts"] += 1
            stats["tuples"] += 1
    for bits, degree in ((3, 2), (4, 2), (3, 3)):
        size = 1 << bits
        tests = (tuple(range(degree+1)), (0, 1), (0, size//2))
        seen = [Counter() for _ in tests]
        for a in range(size):
            for coeff in product(range(0, size, 2), repeat=degree):
                poly = (a, coeff[0]+1, *coeff[1:])
                word = tuple(address(poly, x, size) for x in range(size))
                assert len(set(word)) == size
                layer = list(word[:degree+1])
                deltas = []
                while layer:
                    deltas.append(layer[0])
                    layer = [(y-x) % size for x, y in zip(layer, layer[1:])]
                for entry in word:
                    assert deltas[0] == entry
                    for k in range(degree):
                        deltas[k] = (deltas[k]+deltas[k+1]) % size
                for indices, counts in zip(tests, seen):
                    counts[tuple(word[i] for i in indices)] += 1
                stats["permutations"] += 1
        for indices, counts in zip(tests, seen):
            depth = 1+max(sum(valuation(i-j) for j in indices if j != i) for i in indices)
            for cut in (depth, depth-1):
                modulus = 1 << cut
                fibers = Counter(tuple(x % modulus for x in row) for row in counts)
                target = (size//modulus)**len(indices)
                assert all(v == target for v in fibers.values()) == (cut == depth)
                assert len(set(counts.values())) == 1
                stats["conditioned fibers"] += len(fibers)
    assert sum(min(5, 2**(23-i)-1) for i in range(1, 23)) == 104
    print("dyadic fibers", dict(stats))


def multiplicity(i, j):
    if not j:
        return i
    if not i:
        return j
    return j*2**(i-1)


def coeff(a, b, degree):
    return sum(multiplicity(i, degree-i)*comb(a, i)*comb(b, degree-i)
               for i in range(degree+1))


def credit(z, w):
    return int(z == 1 or (z % 2 == 0 and w == 1))


def decoder():
    stats = Counter()
    for z, w in product(range(31), repeat=2):
        value = sum((-1)**(d-1)*coeff(z, w, d) for d in range(1, 7))
        assert value <= credit(z, w)
        if z+w <= 6:
            assert value == credit(z, w)
        stats["minorants"] += 1
    for first, second in ((4, 4), (5, 3), (3, 5), (2, 6)):
        for raw in range(1 << (first+second)):
            left = [i for i in range(first) if raw >> i & 1]
            right = [i for i in range(second) if raw >> (first+i) & 1]
            row = left if len(left) % 2 else right
            tag = 0
            for i in row:
                tag ^= i
            if credit(len(left), len(right)):
                assert row == [tag]
                stats["zero tags"] += tag == 0
            stats["overloaded wrong"] += len(row) > 1 and tag not in row
            stats["words"] += 1
    assert stats["zero tags"] and stats["overloaded wrong"]
    print("decoding", dict(stats))


LIMIT = 2**22
LN_LOW = Q(".69314718055994530941")
LN_HIGH = Q(".69314718055994530942")
WHEEL_LOW = Q(".03240017066179")
WHEEL_HIGH = Q(".03240017180909")
LOW = 1/(WHEEL_HIGH*(E-30)*LN_HIGH)-Q(1, 2**58)
HIGH = 1/(WHEEL_LOW*(E-34)*LN_LOW)+Q(1, 2**58)
EXTRA = 1/(WHEEL_LOW*(E-289)*LN_LOW*2**25)+Q(1, 2**127)
LOSS = Q(".002002")+Q(1, 2**40)+Q(1, 2**60)+Q(2, 2**100)


@cache
def gross(a, b):
    return sum(coeff(a, b, k)*(-1)**(k-1)*LOW**k for k in range(1, 7))


def exact_basis(values):
    """Bernstein coefficients of a degree-d polynomial sampled at i/d."""
    n = len(values)-1
    power = [Q(0)]*(n+1)
    basis = [Q(1)]
    for k in range(n+1):
        for i, value in enumerate(basis):
            power[i] += value*values[0]
        values = [b-a for a, b in zip(values, values[1:])]
        basis = [(n*a-k*b)/(k+1) for a, b in zip([0]+basis, basis+[0])]
    return [sum(power[i]*Q(comb(k, i), comb(n, i)) for i in range(k+1))
            for k in range(n+1)]


def certify_cost():
    # The high lifts of each six-tuple are independent on all good classes.
    assert 1+105+2*58-367+105 == -40
    assert 117_698_471 < E and 3*117_521_799-E-26 > 60
    assert (1+Q(4, 2**64))*(E-34) < E-33
    assert (1-Q(4, 2**64))*(E-30) > E-31
    for da, db in ((1, 0), (0, 1)):
        grid = [(LIMIT+1)*i//5 for i in range(6)]
        assert (LIMIT+1) % 5 == 0
        values = [exact_basis([gross(a+da, b+db)-gross(a, b)-EXTRA for a in grid])
                  for b in grid]
        lower = min(min(exact_basis(list(col))) for col in zip(*values))
        assert lower > Q(".0000000128") and lower/LOW > Q(".09")
        print("forward difference", da, db, float(lower))
    assert 2*LIMIT*HIGH < Q(9, 8)
    assert 32*2*LIMIT*(HIGH-LOW)*4 < Q(".000007")
    for total, split in ((7_234_701, 3_483_207), (7_234_702, 3_483_207),
                         (7_234_703, 3_483_208)):
        def value(a):
            return gross(a, total-a)-LOSS
        left = 4*((total-LIMIT)//4)
        grid = [left+i*((LIMIT-left)//4) for i in range(5)]
        curvatures = exact_basis([value(i+2)-2*value(i+1)+value(i) for i in grid])
        assert max(curvatures) < Q("-1.9e-14")
        assert value(split) > max(value(split-1), value(split+1))
        assert (value(split) >= Q(1, 2)) == (total >= 7_234_702)
        assert (value(split)-total*EXTRA >= Q(1, 2)) == (total >= 7_234_703)
        print("optimal total, split, exact, ordinary", total, split, float(value(split)),
              float(value(split)-total*EXTRA))
    for size in (3_620_823, 3_620_824, LIMIT):
        net = gross(size, size)-LOSS
        assert (net > Q(1, 2)) == (size >= 3_620_824)
        print("balanced, exact, ordinary", size, float(net), float(net-2*size*EXTRA))
    base = E//2+425+5*(117_698_471-1)
    wheel = 48_574_163-6
    accept = Q(35, 16)*WHEEL_LOW
    print("packed stream expected upper and cap",
          int((base+wheel/accept)/8)+2, (base+1024*wheel+7)//8)
    for n in (7_234_702, 7_234_703, 2*LIMIT):
        for price in (Q(".001"), Q(0)):
            path = 546_863_815*Q(".0066899224")+761_534_824*price
            remaining = (365-75)*86400-10_800-60-2*path-9*n*Q(".001")
            print("slots, linear s, remaining s", n, float(price), int(remaining))



def moment_dual():
    # Uniformly place a random total on the two finite groups.
    n = 2*LIMIT
    masses = {12: comb(n, 5)*LOW**5/comb(12, 5)}
    for i in reversed(range(5)):
        masses[i] = comb(n, i)*LOW**i-sum(comb(j, i)*p for j, p in masses.items())
    assert min(masses.values()) > 0 and sum(masses.values()) == 1
    joint = {(i, k-i): p*comb(LIMIT, i)*comb(LIMIT, k-i)/comb(n, k)
             for k, p in masses.items() for i in range(k+1)}
    for i in range(6):
        for j in range(6-i):
            check = sum(p*comb(z, i)*comb(w, j) for (z, w), p in joint.items())
            assert check == comb(LIMIT, i)*comb(LIMIT, j)*LOW**(i+j)
    score = sum(p*credit(z, w) for (z, w), p in joint.items())
    assert score < Q(".487")
    print("degree-five finite obstruction", float(score), [float(masses[i]) for i in sorted(masses)])
    for total, first in ((7_234_701, 3_483_207), (7_234_702, 3_483_207)):
        assert total*LOW < 1
        joint = {}
        for i in range(7):
            for j in range(7-i):
                tail = sum(comb(total-i-j, t)*(-LOW)**t for t in range(7-i-j))
                joint[i, j] = comb(first, i)*comb(total-first, j)*LOW**(i+j)*tail
        assert min(joint.values()) >= 0 and sum(joint.values()) == 1
        for i in range(7):
            for j in range(7-i):
                check = sum(p*comb(z, i)*comb(w, j) for (z, w), p in joint.items())
                assert check == comb(first, i)*comb(total-first, j)*LOW**(i+j)
        assert sum(p*credit(z, w) for (z, w), p in joint.items()) == gross(first, total-first)
    print("sharp degree-six moment laws", 2)


def explicit_cost():
    # Bounds for the all-wheel square-class obstruction.
    bound = 3+48_574_163+272
    assert bound < 25*2**21
    with ctx.workprec(120):
        top = 94*arb(2).log()
        upper = arb("1.782")*top*(1+1/(2*top**2))
        assert (upper*arb(".03240017180909")).log()+arb(2)**(-6) < arb("1.35")
    assert Q("1.35")*2**25/(2**25-1) < 2*LN_LOW
    assert Q(1, 4)-Q("1.35")**4/24-4*Q(2**(88*3), 2**272) > Q(9, 100)
    assert E-33-2*bound == 235_043_931
    assert Q(E, 25*2**25) < Q(2, 5)
    for p in (33_563_407, 33_565_087):
        assert fmpz(p).is_prime() and p % 840 == 367
    assert 33_563_407*33_565_087 < 2**51
    print("coprime witness bits, minimum grid log", bound, E-33-2*bound)



def end_to_end():
    stats = Counter()
    for size in (8, 16, 32, 64):
        labels = [127+480*x for x in range(size)]
        flags = [sum(jacobi(i, n) for i in window(n)) % 2 for n in labels]
        assert flags == [int(fmpz(n).is_prime()) for n in labels]
        for seed in range(20):
            polynomial = (seed, 2*seed+1, 6, -2*seed, 12, 2*seed+2)
            xs = [address(polynomial, i, size) for i in range(size)]
            assert len(set(xs)) == size
            for a, b in ((3, 4), (4, 3), (size//2, size//2)):
                first = sum(flags[x] for x in xs[:a])
                second = sum(flags[x] for x in xs[a:a+b])
                offset, length = (0, a) if first % 2 else (a, b)
                tag = 0
                for i in range(length):
                    if flags[xs[offset+i]]:
                        tag ^= i
                if tag < length:
                    x = address(polynomial, offset+tag, size)
                    success = bool(fmpz(labels[x]).is_prime())
                else:
                    success = False
                    stats["out of range"] += 1
                assert success >= credit(first, second)
                stats["credited"] += credit(first, second)
                stats["prime"] += success
                stats["panels"] += 1
    print("end to end", dict(stats))



if __name__ == "__main__":
    direct()
    grid_search()
    mask_orders(masks())
    shifts()
    lift_checks()
    decoder()
    end_to_end()
    moment_dual()
    certify_cost()
    explicit_cost()

