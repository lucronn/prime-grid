"""Replay joint-mask rank prices, carry filters and signed miniature bands."""

from fractions import Fraction
from itertools import product
from math import ceil, comb, isqrt, log2, prod

from prime_norm_window_weightcuts import rank


BITS = 110730962
MID = BITS//2
CUT = 37585
WINDOW = 41500
UNIT = 1 << 144
TRAFFIC = 19018314*320000000000*8
SLOTS = 24*4*32768

# bits per visit, weight per bit difference, dual multiplier,
# three thresholds for the outward width increase, expected rank interval
SCENARIOS = (
    (1, 1, "5.263e-11", (0, 11776, 32977), (28210, 28216)),
    (1, 2, "4.556e-11", (0, 14403, 34563), (29351, 29355)),
    (128, 1, "4.447e-9", (0, 19604, 36512), (31409, 31414)),
    (128, 2, "3.422e-9", (0, 21132, 37586), (32098, 32102)),
    (BITS, 1, ".0137862", (14991, 34812, 37586), (51646, 51653)),
    (BITS, 2, ".0129031", (16107, 35847, 37586), (53107, 53113)),
)


def mass_bounds():
    """Wallis bounds and exact outward rounding on the binomial recurrence."""
    pi_lower = 3141592653589793238
    scale = UNIT**2*10**18
    low = [isqrt(2*scale//((pi_lower+1)*(2*MID+1)))]
    high = [isqrt(scale//(pi_lower*MID))+1]
    for j in range(WINDOW+3):
        low.append(low[-1]*(MID-j)//(MID+j+1))
        high.append((high[-1]*(MID-j)+MID+j)//(MID+j+1))
    # Bound the small tail directly to avoid subtracting the Wallis
    # normalization error from a nearly complete probability.
    last = len(high)-1
    beyond = ceil(Fraction(high[-1]*(MID-last), 2*last+1))
    assert 2*(sum(high[CUT+1:])+beyond) < UNIT >> 40
    return low, high


def dual_bound(low, bits, z, multiplier):
    available = Fraction(TRAFFIC*10**8, SLOTS*99998470*bits)
    coefficients = [multiplier*comb(MID-WINDOW, j)*z**j for j in range(6)]
    assert coefficients[4]*low[WINDOW] >= 4*UNIT
    assert coefficients[5]*low[WINDOW] >= 2*WINDOW*UNIT
    numerators = [c.numerator for c in coefficients]
    denominators = [c.denominator for c in coefficients]

    def local(j):
        # Each term is a lower bound for the allowed price of a single
        # level in every jump of the corresponding length that covers it.
        one = low[j+1]*numerators[1]//denominators[1]
        two = low[j+2]*numerators[2]//denominators[2]
        three = low[j+3]*numerators[3]//denominators[3]
        return min(UNIT, (UNIT+one)//2, (UNIT+two)//3, (UNIT+three)//4)

    omission_price = local(CUT)//low[CUT]
    total = min(local(0), omission_price*low[0])
    for j in range(1, WINDOW+1):
        total += 2*min(local(j), omission_price*low[j])
    return (Fraction(total, UNIT) - Fraction(omission_price, 2**40)
            - multiplier*available)


def weight_intervals(thresholds):
    limits = (0,) + thresholds + (CUT+1,)
    for sign in (1, -1):
        for width in range(1, 5):
            low = max(int(sign < 0), limits[width-1])
            high = limits[width]
            for start in range(low, high, width):
                end = min(high, start+width)-1
                yield (start, end) if sign > 0 else (-end, -start)


def block_cost(upper, bits, z, thresholds):
    terms = mass = levels = 0
    for start, end in weight_intervals(thresholds):
        terms += 1
        levels += end-start+1
        for i in range(start, end+1):
            remaining = MID-i
            contribution = 1
            for d in range(1, end-i+1):
                contribution += comb(remaining, d)*z**d
            mass += upper[abs(i)]*contribution
    assert levels == 2*CUT+1
    # m_0 times the relative shell tolerance is below one.
    share = Fraction(SLOTS*bits*mass, UNIT*TRAFFIC)
    assert share < 1
    return terms, share


def calendar():
    lower, upper = mass_bounds()
    for bits, z, multiplier, limits, expected in SCENARIOS:
        bound = dual_bound(lower, bits, z, Fraction(multiplier))
        terms, share = block_cost(upper, bits, z, limits)
        print("bits, z, dual, terms, traffic share",
              bits, z, float(bound), terms, float(share))
        assert (ceil(bound), terms) == expected
        assert terms < bound*Fraction(101, 100)
    for d in (2, 3):
        # Each selected bit pair 01 becomes 10 under addition.
        extra = Fraction(comb(MID, d))*(Fraction(1, 4**d)-Fraction(1, 2**40))
        visits = extra*SLOTS*Fraction(99998470, 10**8)
        assert visits > TRAFFIC
        print("carry-only log2 visits", d, log2(float(visits)))
    assert comb(BITS, 3) > 2**77


def pivot_checks():
    prices = (3, 2, 2, 3)  # In quarters of a rank unit.
    cases = jumps = 0
    for rows in product(range(16), repeat=4):
        pivots = charge = i = 0
        while i < 4:
            if rows[i] >> i & 1:
                j = rows[i].bit_length()-1
                charge += max(0, sum(prices[i:j+1])-4)
                jumps += int(j > i)
                pivots += 1
                i = j+1
            else:
                charge += prices[i]
                i += 1
        assert pivots <= rank(rows)
        assert 4*pivots+charge >= sum(prices)
        cases += 1
    print("chain matrices, strict jumps", cases, jumps)


def join_degrees(left, right, shift):
    out = [set() for _ in range(4)]
    for d in range(4):
        for i in range(d+1):
            for a, b in product(left[i], right[d-i]):
                value = a+(b << shift)
                assert value not in out[d]
                out[d].add(value)
    return out


def sparse_displacements(bits):
    single = [{0}, {1}, set(), set()]
    if bits == 1:
        return single
    half = sparse_displacements(bits//2)
    out = join_degrees(half, half, bits//2)
    if bits % 2:
        out = join_degrees(out, single, bits-1)
    return out


def gate_checks():
    tested = short_errors = carry_examples = 0
    for b in range(1, 9):
        powers = sparse_displacements(b)
        for d, terms in enumerate(powers):
            assert terms == {j for j in range(2**b) if j.bit_count() == d}
        costs = [0, 0]
        for x, y in product(range(2**b), repeat=2):
            left, right = x.bit_count(), y.bit_count()
            delta = (y-x) % (2**b)
            carries = sum(((x % (2**k)) + (delta % (2**k))) >> k
                          for k in range(1, b+1))
            overflow = int(x+delta >= 2**b)
            excess = left+delta.bit_count()-right
            assert excess == carries+overflow
            tested += 1
            if left//4 != right//4:
                continue
            allowed = x & y == x
            sparse = delta.bit_count() <= 3
            assert (sparse and excess % 7 == 0) == allowed
            short_errors += (sparse and excess % 6 == 0) != allowed
            if allowed:
                costs[0] += 1
                costs[1] += 2**(right-left)
            if left == right and x != y and sparse:
                carry_examples += 1
        for z, actual in enumerate(costs, 1):
            predicted = sum(comb(b, i)*comb(b-i, j-i)*z**(j-i)
                            for i in range(b+1)
                            for j in range(i, min(b+1, i//4*4+4)))
            assert predicted == actual
    assert short_errors and carry_examples
    print("carry pairs, short period errors, false equal weights",
          tested, short_errors, carry_examples)


def rotated_checks():
    xs = [36*w*w+21*w for w in range(-26, 27)]
    ys = [2*z*z+z for z in range(-80, 81)]
    sites = [((x+y)//27, x, y) for x, y in product(xs, ys) if (x+y) % 27 == 0]
    tested = once_errors = no_gate_errors = 0
    for b, odd in product((2, 4, 6), (1, 5)):
        size = 2**b
        inverse = pow(27*odd, -1, size)
        for start in range(32, 223, 19):
            expected = [0]*4
            union = [0]*4
            filtered = [0]*4
            incidence = [0]*4
            no_gate = [0]*4
            for site, x, y in sites:
                if (site-start) % odd:
                    continue
                delta = ((start-site)//odd) % size
                i = (site-start+odd*delta)//(odd*size)
                if not 0 <= i < 4:
                    continue
                a = (7+inverse*(x-27*start)) % size
                c = (7-inverse*y) % size
                if site == start+i*odd*size:
                    expected[i] ^= 1
                if a.bit_count()//4 != c.bit_count()//4:
                    continue
                allowed = comb(c, a) % 2
                union[i] ^= allowed
                incidence[i] ^= (allowed*2**((a ^ c).bit_count())) % 2
                d = delta.bit_count()
                no_gate[i] ^= int(d <= 3)
                if d <= 3 and (a.bit_count()+d-c.bit_count()) % 7 == 0:
                    filtered[i] ^= 1
            assert union == filtered and expected == incidence
            once_errors += sum(x != y for x, y in zip(union, expected))
            no_gate_errors += sum(x != y for x, y in zip(filtered, no_gate))
            tested += 4
    assert once_errors and no_gate_errors
    print("rotated replies, once-only errors, missing gate errors",
          tested, once_errors, no_gate_errors)


def probe_checks():
    cases = errors = 0
    for b in range(1, 5):
        words = range(2**b)
        intervals = [(x, y, [j for j in words if x & j == x and j & y == j])
                     for x, y in product(words, repeat=2) if x & y == x]
        for gates in product(((0, 0), (0, 1), (1, 0), (1, 1)), repeat=b):
            values = [prod(g[(j >> i) & 1] for i, g in enumerate(gates))
                      for j in words]
            for x, y, interval in intervals:
                exact = sum(values[j] for j in interval) % 2
                left = prod(g[1] for i, g in enumerate(gates) if x >> i & 1)
                right = prod(g[0] for i, g in enumerate(gates) if not (y >> i & 1))
                changed = prod(g[0] ^ g[1] for i, g in enumerate(gates)
                               if (y-x) >> i & 1)
                assert left*right*changed == exact
                errors += left*right != exact
                cases += 1
    assert errors
    print("product probes, missing multiplier errors", cases, errors)


if __name__ == "__main__":
    pivot_checks()
    gate_checks()
    rotated_checks()
    probe_checks()
    calendar()
