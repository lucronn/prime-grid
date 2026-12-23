"""Exact controls for a single finite Gaussian theta trace, with column decoding."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, isqrt, prod

from flint import arb, ctx

from prime_norm_half_tags import recurrence
from prime_norm_prefix import H, LOSS
from prime_norm_slope_order import inert_supply
from prime_norm_window_ternary import square_root
from quadratic_line_radius_strip_singular_grid_cmshift import field
from quadratic_line_radius_strip_singular_grid_cmspinoddeisorbitrank import binary_rank
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval, median, positive, trial
from structure import primes_through


ROWS, COLUMNS = 2**16, 2**12
G_EXP, D_EXP = 209_590_327, 70_000_000
CAPACITY = 3**9
ANCHOR_BITS = 221_245_434
SLOPE_BITS = ANCHOR_BITS-65
LEVEL_BITS = 105_000_000
ORDER_EXP = 221_245_398
TAGS, POSITION, _ = field(17)
ORDER = len(TAGS)


def triangular(i):
    return i*(i+1)//2


def scale(value, shift):
    return TAGS[(POSITION[value]+shift) % ORDER] if value else 0


def row_factor(poly, shift, exponent, period, weight=1):
    """Multiply by (1+alpha^weight z^-shift)^exponent using its binary digits."""
    for bit in range(exponent.bit_length()):
        power = 1 << bit
        if power & exponent:
            result = defaultdict(int, poly)
            for degree, value in poly.items():
                result[(degree-power*shift) % period] ^= scale(value, power*weight)
            poly = {k: v for k, v in result.items() if v}
    return poly


def fifth(poly, period):
    result = defaultdict(int)
    for i, a in poly.items():
        for j, b in poly.items():
            result[(i+4*j) % period] ^= scale(a, 4*POSITION[b])
    return {k: v for k, v in result.items() if v}


def trace(poly, g, capacity):
    """Project to multiples of g, then reduce by the ternary cyclotomic."""
    out = [0]*(2*capacity)
    for power, value in poly.items():
        j, rem = divmod(power, g)
        if rem:
            continue
        if j < 2*capacity:
            out[j] ^= value
        else:
            out[j-capacity] ^= value
            out[j-2*capacity] ^= value
    return out


def response(g, capacity, rows, radius, start, step, root=True, weight=1):
    period = 3*g*capacity
    offset = start*pow(5, -1, period) if root else start
    unary = defaultdict(int)
    for i in range(radius):
        unary[(triangular(i)-offset) % period] ^= 1
    assert (rows-1) % 5 == 0
    v = row_factor(unary, step, (rows-1)//5, period, weight)
    return trace(fifth(v, period), g, capacity)


def panel(g, capacity, rows, radius, start, step, width, stats):
    """Independent positive integer counts, including the clipped surplus columns."""
    out = [0]*(2*capacity)
    marked = [[] for _ in range(width+1)]
    assert 0 <= start <= start+(rows-1)*step < 2*g
    assert 8*(width+2)*g+5 < 4*radius**2
    assert 5*triangular(radius-1) < 2*g*capacity and width < capacity-1
    for u in range(rows):
        anchor = start+u*step
        for j in range(1, width+1):
            n = 8*(anchor+j*g)+5
            if positive(n, 4) % 2:
                marked[j].append(u)
            stats["integer labels"] += 1
        for x, y in product(range(1, 2*radius, 2), repeat=2):
            j, rem = divmod(x*x+4*y*y-5-8*anchor, 8*g)
            if rem:
                continue
            if j == -1:
                out[capacity-1] ^= TAGS[u]
                out[2*capacity-1] ^= TAGS[u]
                stats["negative spill pairs"] += 1
            else:
                out[j] ^= TAGS[u]
                stats["upper spill pairs"] += j > width
    for j in range(1, width+1):
        direct = 0
        for u in marked[j]:
            direct ^= TAGS[u]
        assert out[j] == direct
        if len(marked[j]) == 1:
            assert POSITION[out[j]] == marked[j][0]
            stats["isolated"] += 1
        stats["multiple"] += len(marked[j]) > 1
        stats["last marked column"] += j == width and bool(marked[j])
    return out


def trace_tests():
    stats = Counter()
    for g, d, radius, width in [(9, 3, 9, 2), (27, 3, 19, 4),
                                (81, 3, 32, 4), (243, 9, 52, 3)]:
        k = g//d
        for a in sorted({0, 1, k//2, k-2, k-1}):
            for b in range(1+(k-1)//16):
                start = (d-1)//2+d*a
                step = d*b
                args = (g, 27, 16, radius, start, step)
                expected = panel(*args, width, stats)
                actual = response(*args)
                assert actual == expected
                small = response(g, 3, *args[2:])
                stats["too short"] += small[1:width+1] != actual[1:width+1]
                stats["missing fifth root"] += response(*args, root=False) != actual
                stats["wrong weight"] += response(*args, weight=2) != actual
                stats["outputs"] += len(actual)
                stats["panels"] += 1
    # The small panels above are dense. Force a singleton at the very last cell.
    args = (2187, 27, 16, 163, 1+3*61, 3)
    isolated = panel(*args, 4, stats)
    assert response(*args) == isolated and POSITION[isolated[4]] == 15
    stats["outputs"] += len(isolated)
    stats["panels"] += 1
    assert all(stats[key] for key in ("too short", "wrong weight", "missing fifth root",
                                       "negative spill pairs", "upper spill pairs",
                                       "multiple", "last marked column", "isolated"))
    assert len(set(TAGS[:ROWS])) == ROWS and POSITION[TAGS[ROWS-1]] == ROWS-1
    for step in (0, 1, 3, 16, 25):
        period = 81
        factor = row_factor({0: 1}, step, (ROWS-1)//5, period)
        direct = defaultdict(int)
        for u in range(ROWS):
            direct[-u*step % period] ^= TAGS[u]
        assert fifth(factor, period) == {k: v for k, v in direct.items() if v}
        stats["physical row terms"] += ROWS
    print("trace", dict(stats))


def table_tests():
    """Trace through D first. Reconstruct all starts in the twisted basis."""
    stats = Counter()
    for g, d, radius in [(9, 3, 9), (27, 3, 19), (81, 3, 32)]:
        k, cap, rows = g//d, 27, 16
        offset = (d-1)//2
        first = response(d, cap*k, 1, radius, offset, 0)
        assert any(first)
        for b in range(1+(k-1)//rows):
            period = 3*cap*k
            packed = row_factor({i: v for i, v in enumerate(first) if v}, b, rows-1, period)
            table = trace(packed, 1, cap*k)
            intact = 0
            for a in range(k):
                answer = response(g, cap, rows, radius, offset+d*a, d*b)
                assert table[a::k] == answer
                if a+b < k:
                    for j in range(1, 4):
                        edge = table[a+j*k] ^ scale(table[a+b+j*k], 1)
                        assert edge == first[a+j*k] ^ scale(first[a+rows*b+j*k], rows)
                        assert not first[a+j*k] or edge
                        stats["row differences"] += 1
                intact += any(answer)
                stats["anchor words"] += 1
            assert 2*intact >= sum(any(first[a::k]) for a in range(k))
            # Row zero is isolated by bit zero with 16 rows in this polynomial basis.
            word = sum((v & 1) << i for i, v in enumerate(table))
            assert word == sum(v << i for i, v in enumerate(first))
            length = 2*cap*k
            modulus = (1 << length) + (1 << (length//2)) + 1
            shifts = []
            for _ in range(length):
                shifts.append(word)
                word <<= 1
                if word >> length:
                    word ^= modulus
            assert binary_rank(shifts) == length
            assert binary_rank([0]*length) == 0
            rotated = trace({(i+1) % period: x for i, x in enumerate(table)}, 1, cap*k)
            assert rotated[1::k] == table[0::k]
            assert rotated[:1] == [table[-1]]
            stats["wrong ordinary wrap"] += rotated != [table[-1]]+table[:-1]
            stats["full ranks"] += 1
            stats["rank sum"] += length
    assert stats["wrong ordinary wrap"]
    print("intermediate projection", dict(stats))


def minimum_order(tape):
    low, high = -1, len(tape)
    while high-low > 1:
        mid = (low+high)//2
        if recurrence(tape, mid):
            high = mid
        else:
            low = mid
    return high


def recurrence_tests():
    """Compose a one-column read with a recurrence on the original finite domain."""
    stats = Counter()
    for k, d in [(81, 3), (243, 9)]:
        g = k*d
        for j in range(1, 4):
            marks = [positive(1+4*d+8*(g*j+d*a), 4) % 2 for a in range(k+45)]
            scalar = minimum_order(marks[:k])
            assert scalar > 0
            for b in range(4):
                words = []
                for a in range(k):
                    word = 0
                    for u in range(16):
                        if marks[a+u*b]:
                            word ^= TAGS[u]
                    words.append(word)
                for mask in (1, 2, 3, 7, 65, 32771, 65535):
                    indices = [u*b for u in range(16) if mask & (1 << u)]
                    tape = [(x & mask).bit_count() % 2 for x in words]
                    assert tape == [sum(marks[a+i] for i in indices) % 2 for a in range(k)]
                    order = minimum_order(tape)
                    if not b and len(indices) % 2 == 0:
                        assert not order
                        stats["zero polynomial"] += 1
                    else:
                        assert order+max(indices) >= scalar
                        stats["nonzero filters"] += 1
                        stats["actual order drop"] += order < scalar
    assert stats["actual order drop"] and stats["zero polynomial"]
    print("one-bit order", dict(stats))


def lifted_indices(target, depth, radius):
    """All 0 <= i < radius with F(i) congruent to target modulo 3^depth."""
    modulus = 3**depth
    delta = (8*target+1) % modulus
    if not delta:
        step = 3**((depth+1)//2)
        yield from range((step-1)//2, radius, step)
        return
    valuation = 0
    while not delta % 3:
        delta //= 3
        valuation += 1
    if valuation % 2 or delta % 3 == 2:
        return
    multiplier = 3**(valuation//2)
    step = modulus//multiplier
    root = multiplier*square_root(delta, depth-valuation)
    for signed in (root, -root):
        first = (signed-1)*pow(2, -1, step) % step
        yield from range(first, radius, step)


def one_phase(power, depth, capacity, rows, radius, start, step, weight):
    g = 3**depth
    out = defaultdict(int)
    for u in range(rows):
        required = start+u*step-power
        target = required*pow(weight, -1, g) % g
        for i in lifted_indices(target, depth, radius):
            j, rem = divmod(weight*triangular(i)-required, g)
            assert not rem
            out[j % (3*capacity)] ^= TAGS[u]
    return trace(out, 1, capacity)


def completion_tests():
    stats = Counter()
    for depth in range(1, 7):
        g = 3**depth
        for target in range(g):
            for radius in (isqrt(g), 2*isqrt(g)+3, g+1):
                direct = [i for i in range(radius) if triangular(i) % g == target]
                assert sorted(lifted_indices(target, depth, radius)) == direct
                assert len(direct) <= 2*(1+radius/isqrt(g))
                stats["root intervals"] += 1
        for a in (1, 2, 5, 7):
            for b in range(min(16, g)):
                support = set()
                for i in range(g):
                    support.symmetric_difference_update({(a*i*i+b*i+5) % g})
                assert support == {(5-b*b*pow(4*a, -1, g)) % g}
                stats["full sums"] += 1
    for depth, d, radius in [(3, 3, 15), (4, 9, 27), (5, 9, 51)]:
        g = 3**depth
        cap, rows = 27, 16
        period = 3*g*cap
        for weight in (1, 4):
            # Collapse the opposite full triangular interval by reflection.
            opposite = (5-weight)*pow(-8, -1, period) % period
            for power in (opposite, 0, 1, 5, 27, 31):
                possible = set()
                for a in range(g//d):
                    start = (d-1)//2+d*a
                    wave = defaultdict(int)
                    for i in range(radius):
                        wave[(power+weight*triangular(i)-start) % period] ^= 1
                    direct = trace(row_factor(wave, d, rows-1, period), g, cap)
                    lifted = one_phase(power, depth, cap, rows, radius, start, d, weight)
                    assert direct == lifted
                    if any(lifted):
                        possible.add(a)
                    stats["phase traces"] += 1
                hits = sum((power+weight*triangular(i)-(d-1)//2) % d == 0
                           for i in range(radius))
                assert len(possible) <= rows*hits
                assert hits <= 2*(1+radius/isqrt(d))
                stats["support bounds"] += 1
    # A position chosen with the whole anchor can follow a specific coefficient.
    for start in range(81):
        forced = one_phase(start, 4, 27, 1, 5, start, 0, 1)
        assert forced[0] == 1
        stats["adaptive hits"] += 1
    print("completion", dict(stats))


def quadratic_phase_tests():
    """Check both sides of the support/period bound after an affine substitution."""
    stats = Counter()
    for g in (9, 27, 81, 243):
        cap, threshold, stationary = 9, 3, 3
        period = 3*g*cap
        radius = 3*isqrt(g)
        for quadratic, linear in product((0, 1, 3, 5, 9, 27, 81, 243), repeat=2):
            size = gcd(g, gcd(quadratic, linear))
            q = g//size
            if q <= threshold:
                jump = 3*cap*threshold
                for x in range(g):
                    change = jump*(quadratic*(2*x+jump)+linear)
                    assert change % period == 0
                    stats["short periods"] += 1
                continue
            a, b = quadratic//size, linear//size
            bad = set()
            counts = Counter()
            for x in range(q):
                if (2*a*x+b) % stationary == 0:
                    bad.add(x)
                else:
                    counts[(a*x*x+b*x) % q] += 1
            assert len(bad)*stationary <= q
            assert max(counts.values()) <= 2*stationary
            stats["stationary residues"] += len(bad)
            stats["regular roots"] += sum(counts.values())
            for offset, h in product((0, 1, 7, 26), (1, 4)):
                sites = [i for i in range(radius) if (h*triangular(i)+offset) % size == 0]
                assert len(sites) <= 2*(1+radius/isqrt(size))
                predicted = sum(counts[-((h*triangular(i)+offset)//size) % q] for i in sites)
                direct = 0
                for x in range(q):
                    if x not in bad:
                        shift = quadratic*x*x+linear*x+offset
                        direct += sum((h*triangular(i)+shift) % g == 0 for i in range(radius))
                assert predicted == direct
                stats["mixed counts"] += 1
    assert stats["regular roots"] and stats["stationary residues"]
    # Let one surviving phase advance by one column on every anchor.
    answers = [trace({(81*x) % (27*81): 1}, 81, 9) for x in range(81)]
    assert all(any(answer) for answer in answers)
    assert answers[:54] == answers[27:] and answers[0] != answers[9]
    print("quadratic phases", dict(stats))


def value_and_derivative(coefficients, x):
    value = derivative = 0
    for coefficient in reversed(coefficients):
        derivative = derivative*x+value
        value = value*x+coefficient
    return value, derivative


def moving_tests():
    """Split polynomial hits by derivative and check the surviving wrap phase."""
    stats = Counter()
    for depth in range(4, 9):
        g = 3**depth
        cutoff = depth//2
        divisor = 3**cutoff
        spacing = g//divisor
        period = 9*spacing
        for coefficients in [(0,), (7,), (0, 1), (3, 9), (0, 0, 1), (9, -6, 1),
                             (0, -1, 0, 1), (1, 0, -2, 0, 1), (0, 27, -27),
                             (0, -3, 0, 3), (0, 1, 0, 0, 0, -1), (0, 0, 0, 0, 0, 0, 1)]:
            low_classes = set()
            for x in range(g):
                value, derivative = value_and_derivative(coefficients, x)
                shifted, slope = value_and_derivative(coefficients, x+period)
                assert (slope-derivative) % divisor == 0
                if derivative % divisor == 0:
                    assert (shifted-value) % (9*g) == 0
                    if value % g == 0:
                        stats["periodic hits"] += 1
                        short = value_and_derivative(coefficients, x+spacing)[0]
                        stats["lost wrap"] += (short-value) % (9*g) != 0
                    continue
                if value % g:
                    continue
                low_classes.add(x % spacing)
                power = gcd(derivative, g)
                assert power**2 < g
                lifted, modulus = x, g
                for _ in range(4):
                    value, derivative = value_and_derivative(coefficients, lifted)
                    digit = -(value//modulus)*pow(derivative//power, -1, 3) % 3
                    lifted += digit*(modulus//power)
                    modulus *= 3
                    assert value_and_derivative(coefficients, lifted)[0] % modulus == 0
                assert (lifted-x) % spacing == 0
                stats["low lifts"] += 1
            assert len(low_classes) < len(coefficients)
            stats["degree bounds"] += 1
        # A shifted square hits at every x, although its site i moves.
        step = 3**((depth+1)//2)
        for x in range(g):
            i = x % step
            assert (i-x)**2 % g == 0 and 2*(i-x) % divisor == 0
            stats["moving squares"] += 1
    assert stats["lost wrap"] and stats["low lifts"]
    print("moving phases", dict(stats))


def last_trits():
    """All subset counts for the ten-prime sieve on the remaining anchors."""
    primes = primes_through(37)[2:]
    length = 3**10
    assert len(primes) == 10
    wheel = prod(primes)
    keep = prod(F(p-1, p) for p in primes)
    rounding = F(2**len(primes)-1, length)
    rare = F(3**20+1, 2**37)
    assert 2*(D_EXP+20) < G_EXP
    assert keep+rounding+rare < F(".489")
    subsets = [(1, 1)]
    for prime in primes:
        subsets += [(p*prime, -sign) for p, sign in subsets]
    stats = Counter()
    for origin, step in [(0, 1), (1, 8*3**17), (37, 3**108), (1007, 8*3**52)]:
        total = 0
        for modulus, sign in subsets:
            first = -origin*pow(step, -1, modulus) % modulus
            count = len(range(first, length, modulus))
            assert abs(count*modulus-length) < modulus
            total += sign*count
            stats["subset counts"] += 1
        direct = sum(gcd(origin+step*i, wheel) == 1 for i in range(length))
        assert direct == total and F(direct, length) < keep+rounding
        stats["sites"] += length
    print("last trits", dict(stats), "sieve, rare, cap", float(keep+rounding),
          float(rare), float(keep+rounding+rare))


def pointwise_tests():
    stats = Counter()
    for primes, extra in product(range(31), repeat=2):
        total = primes+extra
        credit = F(primes*(9-primes), 20)-F(extra, 5)
        for lost in range(primes+1):
            if lost and total < 2:
                continue
            assert F(primes-lost, total or 1) >= credit-F(lost, 2)
            stats["integer bounds"] += 1
    # Each column can contain empty, prime or composite marks in each row.
    for marks in product(range(3), repeat=9):
        columns = [marks[i:i+3] for i in (0, 3, 6)]
        primes, extra = marks.count(1), marks.count(2)
        singleton = collisions = choices = 0
        for column in columns:
            weight = 0
            for u, mark in enumerate(column):
                if mark:
                    weight ^= TAGS[u]
            count = 3-column.count(0)
            singleton += count == 1 and 1 in column
            collisions += column.count(1)*(count-1)
            choices += 0 <= POSITION[weight] < 3
        assert F(singleton, choices or 1) >= F(primes*(9-primes), 20)-F(extra, 5)-F(collisions, 2)
        stats["3x3 panels"] += 1
    print("selection", dict(stats))


def local_tests():
    primes = primes_through(ROWS)
    ratio = [F(1)]*ROWS
    for p in primes[2:]:
        for gap in range(p, ROWS, p):
            ratio[gap] *= F(p, p-1)
    assert max(ratio) < F("1.74")
    stats = Counter()
    for q in (1, 5, 7, 11, 35, 55, 77, 385):
        support = [p for p in (5, 7, 11) if q % p == 0]
        for width in (1, 2, 4, 8, 12):
            total = 0
            for gap in range(1-width, width):
                allowed = sum(gcd(x*(x+gap), q) == 1 for x in range(q))
                local = prod(F(p*(p-2+(gap % p == 0)), (p-1)**2) for p in support)
                assert F(allowed, q)*ratio[q]**2 == local
                total += (width-abs(gap))*local
                stats["two-prime local cases"] += 1
            assert total/width**2 <= 1+F(2, width)
            stats["gap averages"] += 1
    for p in (5, 7, 11):
        for jump, f in product(range(1, p+1), repeat=2):
            # Same-column divisibility forces the first label to be a unit.
            if gcd(jump, f) == 1:
                continue
            for x in range(1, p+1):
                if gcd(x, jump) == 1:
                    assert all((x+jump*b) % (f*f) for b in range(f*f))
                    stats["excluded square classes"] += 1
    print("local", dict(stats), "max ratio", float(max(ratio)))


def witness(n, d, base):
    w = pow(base, (n-1)//3, n)
    if (w*w+w+1) % n:
        return False
    product_xy, sum_xy = divmod((n-1)//d, d)
    delta = sum_xy**2-4*product_xy
    if delta < 0 or isqrt(delta)**2 != delta:
        return True
    return not (product_xy and sum_xy > isqrt(delta) and (sum_xy-isqrt(delta)) % 2 == 0)


def proof_tests():
    stats = Counter()
    for d in (3, 9, 27, 81):
        for n in range(1+4*d, min(d**3//2, 4500), 8*d):
            is_prime = trial(n)
            hits = 0
            for base in range(1, n):
                order = pow(base, n-1, n) == 1 and gcd(pow(base, (n-1)//3, n)-1, n) == 1
                passed = witness(n, d, base)
                assert not passed or order and is_prime
                if order and not passed:
                    stats["discriminant rejections"] += 1
                hits += passed
            assert 3*hits == 2*(n-1)*is_prime
            stats["proof inputs"] += 1
            stats["primes"] += is_prime
            stats["bases"] += n-1
    # Force a composite with order three at the end of the powering chain.
    n = 163*487
    assert n % 8 == 5 and n % 81 == 1 and 2*n < 81**3
    w = pow(7, (n-1)//3, n)
    assert not (w*w+w+1) % n and not witness(n, 81, 7)
    stats["forced discriminant rejection"] += 1
    assert stats["primes"] and stats["proof inputs"] > stats["primes"]
    print("certificates", dict(stats))


def physical():
    ctx.prec = 160
    ln2, ln3 = arb(2).log(), arb(3).log()
    log_g = G_EXP*ln3/ln2
    log_d = D_EXP*ln3/ln2
    log_k = log_g-log_d
    assert ANCHOR_BITS-1 < log_k < ANCHOR_BITS
    assert SLOPE_BITS+16+48 < log_k
    assert SLOPE_BITS+16 < ORDER_EXP-12
    assert ORDER_EXP+35 < log_k and inert_supply(25, 34) > ORDER_EXP
    assert binary_rank(TAGS[:17]) == 17
    print("inert supply, scalar log2 lower, filter log2 cap",
          inert_supply(25, 34), ORDER_EXP, SLOPE_BITS+16)
    assert 3*log_d > H+1
    assert (H-30)*ln2 > 99_999_999*arb(10).log()
    scale_g = ((log_g-H+36)*ln2).exp()
    assert 28 < scale_g < 29
    assert 8*(COLUMNS+2)*scale_g+1 < 4*512**2 < 2**36
    max_column = 5*512**2/(2*scale_g)
    assert 23380 < max_column < 23381 < 2*CAPACITY and COLUMNS < CAPACITY-1
    log_radius = H//2-9
    assert log_radius-log_d/2 < 110_622_724
    assert log_radius-log_g/2 < arb("6.60")
    assert 2*(1+2**arb("6.60")) < 197
    assert 110_622_400+1+67+16+110_622_725+224 < log_k
    assert 2*67+16+221_245_283 < log_k
    assert 380 < 240*ln3/ln2 < 381
    assert 1050*ln3/ln2 > 1664 and 1060*ln3/ln2 < 1681
    assert log_k-49_000_000 > 172_245_433
    assert log_g/2 < 166_096_405
    assert 134+16+8+1+381+1-832 <= -290
    assert F(1, 2**246)+F(1, 2**290)+F(1, 2**500) < F(1, 2**240)
    assert (ROWS-1)//5 == 0x3333 and ((ROWS-1)//5).bit_count() == 8
    assert 2*LEVEL_BITS+1000 < log_k
    assert H//2+30+256+200 < SLOPE_BITS
    print("log2(g,D,K), g/M², column bound", *(float(x) for x in
                                               (log_g, log_d, log_k, scale_g, max_column)))
    print("output bits, target bits", 34*CAPACITY, 17*COLUMNS)
    low, high = log_interval(3)
    eps = F(1, 2**180)
    wheel_ratio = 1/F(".03225094861")
    ceiling = wheel_ratio/((H-34)*low)+eps+F(1, 2**240)
    assert ceiling < F("1.35e-7")
    print("quadratic phase proposal cap", float(ceiling))
    derivative_cut = G_EXP//2-512
    spacing_bits = (G_EXP-derivative_cut)*ln3/ln2
    assert 166_097_216 < spacing_bits and spacing_bits+10*ln3/ln2 < 166_097_233
    assert log_radius+16+134+256+399 < spacing_bits
    assert 172_245_433-166_097_233 > 6_148_199
    sieve_level = 3_000_000
    assert 2*sieve_level+148_000 < 6_148_199
    moving_cap = (1+eps)*wheel_ratio/(sieve_level*low)+F(1, 2**398)
    assert moving_cap < F("1.50e-5")
    print("moving phase proposal cap", float(moving_cap))
    p_min, p_max = 3/(H*high)-eps, 3/((H-34)*low)+eps
    quotient = 3/((H-290)*low)+eps
    assert 2**26*p_min < 1 < 2**27*p_min
    assert log_k-27 > 221_245_406
    assert arb.pi()**2/9 < arb("1.096622712")
    square_sum = F("1.096622712")
    n = ROWS*COLUMNS
    cross = (1+F(1, 2**16))*(1+F(2, COLUMNS))*p_max**2
    within = 36*(1+eps)/(LEVEL_BITS*low)**2
    mean = n*p_min
    factorial = n*n*cross+n*(COLUMNS-1)*within
    false = n*((square_sum-1)*quotient+F(1, 2**126))
    collision = n*ROWS*((1+F(1, 2**16))*F("1.74")*p_max*quotient*square_sum+F(1, 2**126))
    credit = (8*mean-factorial)/20-false/5-collision/2
    net = credit*F(8, 9)-LOSS
    assert net > F(".63")
    print("mean floor, pair cap, false cap, same-column cap, proposal, net",
          *(float(x) for x in (mean, factorial, false, collision, credit, net)))
    squares = H+1
    products = ceil(F(H, 5))+30
    path = (squares+2*products)*SQUARE
    draw_bits = 80*(ANCHOR_BITS+2*H+12)+SLOPE_BITS
    print("draw byte cap, path squares and products, seconds", (draw_bits+7)//8,
          squares, products, float(path))
    remaining = 290*86400-3*3600-120-3*path-F(ROWS+COLUMNS, 1000)
    print("remaining seconds with three paths", int(remaining))
    for chance in (F(1), F(2, 3)):
        tests = [median(p*chance) for p in (p_max, p_min)]
        print("independent direct chance, counts and T4-years", chance, tests,
              [float((count+1)*path/31536000) for count in tests])


if __name__ == "__main__":
    physical()
    trace_tests()
    table_tests()
    recurrence_tests()
    completion_tests()
    quadratic_phase_tests()
    moving_tests()
    last_trits()
    pointwise_tests()
    local_tests()
    proof_tests()
