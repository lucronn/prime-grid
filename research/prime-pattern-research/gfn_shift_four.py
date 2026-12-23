"""Check the 16xy screen, common prime prefixes and both phase orders."""

from collections import Counter
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import product
from math import prod

from flint import fmpz
import gmpy2 as mp
import numpy as np

import gfn_disjoint_grid as disjoint
import gfn_symmetric_budget as budget
import gfn_symmetric_carry as carry
import gfn_symmetric_grid as grid
from gfn_class_screen import first_strikes
from gfn_position_gate import h
from gfn_seed_join import frequent_pairs
from gfn_symmetric_trim import PLAN
from structure import primes_through, progression_primes


SIZE = 2400
LOW, HIGH = carry.LOW >> 4, carry.HIGH >> 4
ENDS = (53216306792, 53696918704, 54074008816, 54400670632,
        54755238460, 55189316578, 55826137939, 56032534376)
PEAK = D("114829.67354324"), D("115966.32391283")
ADVERSE = D("116104.74738445"), D("117254.30502001")


def axis(lo, hi):
    factors = {}
    for x in range(lo, hi+1):
        if x % 3 == 0 or x % 16 == 0:
            continue
        row = tuple(int(p) for p, count in fmpz(x).factor() for _ in range(count))
        assert prod(row) == x and row == tuple(sorted(row))
        if len(row) > 1:
            factors[x] = row
    chosen = sorted(factors, key=lambda x: (factors[x][-1], x))[:SIZE]
    assert len(chosen) == SIZE
    values = sorted(chosen)
    print("Axis, cut, digest", (values[0], values[-1]), (factors[chosen[-1]][-1], chosen[-1]),
          grid.digest(values))
    return values, [factors[x] for x in values]


def prefixes(rows):
    """A repeated prefix of length >2 always has a cached parent."""
    counts = Counter(row[:i] for row in rows for i in range(2, len(row)))
    return sorted((key for key in counts if counts[key] > 1), key=len)


def assemble(rows, nodes, seeds, first, q):
    """Any signed scale is applied to exactly the first occurrence in a row."""
    cache = {(p,): value for p, value in first.items()}
    for node in nodes:
        cache[node] = cache[node[:-1]]*seeds[node[-1]] % q
    products = len(nodes)
    keys = []
    for row in rows:
        size = len(row)-1
        while row[:size] not in cache:
            size -= 1
            assert size >= 1
        value = cache[row[:size]]
        for p in row[size:]:
            value = value*seeds[p] % q
            products += 1
        keys.append(value)
    return keys, products


def pair_plan(rows, inverse):
    """Negative factor labels identify the unique path carrying the signed scale."""
    terms = [list(row) for row in rows]
    if inverse:
        for row in terms:
            row[0] = -row[0]
    nodes = []
    frequent_pairs(terms, lambda x, y: nodes.append((x, y)))
    assert all(max(x, y) > 0 for x, y in nodes)
    assert len({x*y for x, y in nodes}) == len(nodes)
    for row, old in zip(terms, rows, strict=True):
        assert prod(row) == (-1 if inverse else 1)*prod(old)
        assert sum(p < 0 for p in row) == int(inverse)
    return terms, nodes


def check_pairs(plan, seeds, scaled, q, truth):
    rows, nodes = plan
    work = dict(seeds)
    work.update({-p: value for p, value in scaled.items()})
    for x, y in nodes:
        assert x*y not in work
        work[x*y] = work[x]*work[y] % q
    assert [prod(work[p] for p in row) % q for row in rows] == truth
    return len(nodes)+sum(len(row)-1 for row in rows)


def high_checks(left, right, shift=4, *, use_pairs=False):
    x, xs = left
    y, ys = right
    assert shift in (1, 4, 7)
    primes = sorted({2} | {p for row in xs+ys for p in row})
    assert primes[0] == 2 and primes[-1] <= 5000 and all(fmpz(p).is_prime() for p in primes)
    starts = {row[0] for row in ys}
    batches = (len(primes)+127)//128
    forward, reverse = prefixes(xs), prefixes(ys)
    space = 12*(len(primes)+len(starts)+256+max(len(forward), len(reverse)))+2048+4*len(x)+1024
    assert space <= 32768 and len(x) < 4095
    xplan, yplan = pair_plan(xs, False), pair_plan(ys, True)
    nodes = len(xplan[1]), len(yplan[1])
    pair_space = space+12*(max(nodes)-max(len(forward), len(reverse)))
    assert pair_space <= 32768
    print("Primes, starts, batches, cache counts, bytes", len(primes), len(starts),
          batches, len(forward), len(reverse), space)
    raw = sum(len(row)-1 for row in xs+ys)
    fixed = 18+22*(len(primes)-1)+3*(len(primes)-batches)+2*batches+h(shift)+len(starts)
    positions = [grid.bounded.prime(bits, doubled=True) for bits in (73, 76, 77, 78, 79, 82)]
    positions.append(grid.bounded.prime(77, True, doubled=True))
    costs = set()
    for k in positions:
        q = 2*grid.L*k+1
        values = {p: pow(p, grid.L, q) for p in primes}
        assert fmpz(q).is_prime() and pow(values[2], k, q) == 1
        keys, a = assemble(xs, forward, values, values, q)
        assert keys == [pow(v, grid.L, q) for v in x]
        pair_x = check_pairs(xplan, values, {}, q, keys)
        for start in range(0, len(primes), 128):
            batch = primes[start:start+128]
            inverse = grid.invert([values[p] for p in batch], k, q)
            assert inverse is not None
            values.update(zip(batch, inverse, strict=True))
        scale = -pow(values[2], shift, q)
        scaled = {p: scale*values[p] % q for p in starts}
        keys, b = assemble(ys, reverse, values, scaled, q)
        assert keys == [-pow(v << shift, -grid.L, q) % q for v in y]
        pair_y = check_pairs(yplan, values, scaled, q, keys)
        costs.add((a, b, pair_x, pair_y))
        calls = fixed+a+b+h(k)+batches*h(2*k-1)
        assert calls < (23000 if shift == 7 else 16000)
        print("Bits, k, prefix calls, uncached", q.bit_length(), k, calls, calls+raw-a-b)
    q = (1 << 80)-(1 << 40)+1
    assert pow(2, grid.L*(q >> 24), q) == 1 and 97 in primes[:128] and q % 97 == 0
    assert grid.invert([pow(p, grid.L, q) for p in primes[:128]], q >> 24, q) is None
    (a, b, pair_x, pair_y), = costs
    print("Assembly, uncached, constant", (a, b), raw, fixed+a+b)
    assert pair_x+pair_y < a+b
    pair_base = fixed+pair_x+pair_y
    new = budget.screen_price(pair_base, D(1), batches=batches, axes=len(x))
    old = budget.screen_price(fixed+a+b, D(1), batches=batches, axes=len(x))
    print("Greedy nodes, space, assembly, base, new price, savings",
          nodes, pair_space, pair_x, pair_y, pair_base, round(new, 10), round(old-new, 10))
    return pair_base if use_pairs else fixed+a+b, fixed+raw, batches


def primitive(x, y):
    values = np.multiply.outer(np.asarray(x, dtype="<u8"), np.asarray(y, dtype="<u8")).ravel()
    assert LOW <= values[0] < values[-1] <= HIGH
    values.sort()
    unique = values[np.r_[True, values[1:] != values[:-1]]]
    del values
    assert grid.digest(unique) == "05b6362eb553987730d0391dfb9ebb80b509ac1c7481297421e64b602fbc32cb"
    keep = np.ones(len(unique), dtype=bool)
    assert 5**15 <= HIGH < 5**16
    for a in range(7):
        for exponent in primes_through(15):
            first = int(mp.iroot((LOW-1) >> a, exponent)[0])+1
            last = int(mp.iroot(HIGH >> a, exponent)[0])
            powers = np.arange(first | 1, last+1, 2, dtype="<u8")**exponent << a
            idx = np.minimum(unique.searchsorted(powers), len(unique)-1)
            keep[idx[unique[idx] == powers]] = False
    eligible = unique[keep]
    print("Distinct, primitive, removed", len(unique), len(eligible), len(unique)-len(eligible))
    assert grid.digest(eligible) == "cde6dc7f2de9d8a36a89ce8bcf6f0a87311c56a96d793bd78695fe6f2437b250"
    return eligible


def census(x, y):
    values = primitive(x, y)
    primes = progression_primes(2*grid.L, 1 << 40)
    assert primes[23] < 1 << 32 < primes[24]
    first, hits = first_strikes(values, primes, x, y, shift_four=True)
    assert sha256(first.tobytes()).hexdigest() == "e810eb999b91e5bcb52b02436befc45a897cd4444e78cc50f3482eeee2a475ff"
    shallow = values[(first == 0) | (first >= 256)]
    assert grid.digest(shallow) == "ab1a16a764aa9d99767dcaa54fbc45f2ddd8825314107388c9d3e8096373da03"
    print("Pair hits, 32 bits", hits, len(shallow))
    del shallow
    live = values[first == 0]
    assert len(live) >= PLAN.counts[-1]
    assert grid.digest(live) == "fef89666b4304b2f64ffee7a57272a42be50e28c234b13f2d4fd8a3d8d7b2740"
    assert tuple(live[c-1] for c in PLAN.counts) == ENDS
    print("40 bits and endpoints", len(live), live[0], live[-1])
    return live


def covariance(max_shift=10):
    """Upper-bound positive pair correlations on every subset of the physical strip."""
    small = D(0)
    degrees = []
    for g in range(2, 16):
        bound = 0
        for a in range(max_shift-4+1):
            upper = int(mp.iroot(HIGH//(5 << a), g)[0])
            lower = int(mp.iroot(LOW//(5 << a), g)[0])
            bound += (upper-lower+5)//3
        top = int(mp.iroot(HIGH//5, g)[0])
        coprime = top-top//2-top//3+top//6
        neighbors = budget.units.totient(g)*min(bound, coprime)-1
        degrees.append(neighbors)
        small += D(neighbors*(g-1))/(65535-g)
    primes = primes_through(37)[2:]
    assert prod(primes[:-1]) <= HIGH < prod(primes)
    large = D(0)
    for size in range(2, len(primes)):
        support = primes[:size]
        # Dropping primitivity increases the count. Each tuple permits at most one shift.
        def count(i, limit):
            if i == size:
                return 1
            power = support[i]
            total = 0
            while power <= limit:
                total += count(i+1, limit//power)
                power *= support[i]
            return total

        def maximum(p):
            power, exponent = prod(support), 1
            while power*p <= HIGH:
                power *= p
                exponent += 1
            return exponent

        vectors = count(0, HIGH)
        g = maximum(support[0])*maximum(support[-1])-1
        if g >= 16:
            large = max(large, D((vectors-1)*(g-1))/(65535-g))
        print("Support, vectors, minor ceiling", size, vectors, g)
    print("Small degrees, row parts", degrees, float(small), float(large))
    assert small+large < (D(".534") if max_shift == 10 else D(1))


def valuation_limits(counts, n):
    assert n <= sum(counts)
    bottom = budget.height.valuation_floor(counts, n)
    top = (len(counts)-1)*n-budget.height.valuation_floor(counts[::-1], n)
    return 3*n+bottom, 3*n+top


def controls():
    sizes = [2, 1, 3]
    for n in range(1, sum(sizes)+1):
        low, high = valuation_limits(sizes, n)
        choices = []
        for flags in product((0, 1), repeat=sum(sizes)):
            if sum(flags) > n:
                continue
            shift = sum(a*t for a, t in zip((3, 3, 4, 5, 5, 5), flags, strict=True))
            if sum(flags) == n:
                choices.append(shift)
            # A missing job saves the entire revised price, even for a negative premium.
            assert 10*sum(flags)-shift <= 10*n-low
        assert (low, high) == (min(choices), max(choices))
    for a in range(7):
        plain = (4+a)*grid.L-1
        for total in (carry.MIN_STEPS, carry.HEIGHT-2):
            mixed = total-plain
            assert 0 < mixed < carry.MIXED and (mixed+carry.SPAN-1)//carry.SPAN <= 286
            assert (total+carry.SPAN-1)//carry.SPAN-mixed//carry.SPAN <= 81
    print("Valuation and phase controls passed")


def certificate(endpoints=ENDS, shifts=range(4, 11)):
    # Split off all powers of two before building the complementary odd powers.
    for d in endpoints:
        odd = d//(d & -d)
        parts = [carry.grid.component(int(p), 37) for p, _ in fmpz(odd).factor()]
        assert len(parts) <= 9 and prod(parts) < 1 << 369
        assert pow(odd, grid.L, prod(parts)) == 0
        carry.check_tree(3, 1000003, parts)
    for length in (4, 8):
        attempted = primes = accepted = 0
        for odd in range(5, 200, 2):
            if odd % 3 == 0:
                continue
            parts = [int(p) for p, _ in fmpz(odd).factor()]
            for shift in shifts:
                m = (odd << shift)**length
                quotient, rem = divmod(m, 2*prod(parts))
                assert rem == 0
                n = m+1
                passed, _ = carry.check_tree(pow(3, quotient, n), n, parts)
                sign = pow(3, m//2, n) == m
                assert passed == (sign and all(pow(3, m//(2*p), n) != m for p in parts))
                prime = bool(fmpz(n).is_prime())
                assert not passed or prime
                assert not prime or sign
                attempted += 1
                primes += prime
                accepted += passed
        print("Small L, tested, primes, certificates", length, attempted, primes, accepted)
        assert 0 < accepted <= primes


def disjoint_control():
    def rebuild(lo, hi):
        values, codes = disjoint.axis(lo, hi)
        return values, [tuple(disjoint.SEEDS[i] for i in row) for row in codes]

    left = rebuild(632161, 659273)
    right = rebuild(659293, 686495)
    base, raw, batches = high_checks(left, right, shift=1)
    assert (raw, batches) == (16857, 2)
    disjoint.campaign(base)


def campaign(pricing, live):
    base, direct, batches = pricing
    assert SIZE**2 < budget.screen.lookup.PAIRS and 2*SIZE < budget.screen.AXES
    price = budget.screen_price(base, D(1), batches=batches, axes=SIZE)
    uncached = budget.screen_price(direct, D(1), batches=batches, axes=SIZE)
    scaled = budget.screen_price(base, D(2*SIZE)/budget.screen.AXES, batches=batches, axes=SIZE)
    print("Screen, uncached, scaled", *(round(x, 9) for x in (price, uncached, scaled)))
    selected = live[:PLAN.counts[-1]]
    counts = np.bincount(np.bitwise_count((selected & -selected)-1)).tolist()
    assert len(counts) == 7
    gaps = [carry.HEIGHT-1-budget.order.length(16*d) for d in ENDS]
    print("Valuation counts, gaps", counts, gaps)
    assert all(a > b for a, b in zip(gaps, gaps[1:])) and gaps[-1] >= 0
    fees = carry.prices()
    passed = True
    for i, rate in enumerate((D(1), D(".99"))):
        years, peak, n, retries = budget.quote(
            gaps, price, rate, budget.JOINT[i], fees, supply=PLAN, include_matched=True)
        assert all(81*(n-gap) <= budget.recovery.slow_limit(n-gap) for gap in budget.recovery.GAPS)
        low, high = valuation_limits(counts, n)
        print("Additional plain blocks, lower and upper", low, high)
        years += high*grid.L*(budget.PLAIN-budget.MIXED)/budget.YEAR
        steps = n*carry.MIXED+D("1.05")*retries*carry.SPAN
        adverse = peak+steps*D(".000090689225")/budget.YEAR
        peak -= low*grid.L*D(".0000780258")/budget.YEAR
        adverse -= low*grid.L*D(".000168715025")/budget.YEAR
        coarser = (years+(9*n-high)*grid.L*(budget.PLAIN-budget.MIXED)/budget.YEAR,
                   peak+(low-3*n)*grid.L*D(".0000780258")/budget.YEAR,
                   adverse+(low-3*n)*grid.L*D(".000168715025")/budget.YEAR)
        print("Without histogram credit", *(round(t, 9) for t in coarser))
        for name, cost, control in (("archived", years, budget.JOINT[i]),
                                    ("peak", peak, PEAK[i]), ("adverse", adverse, ADVERSE[i])):
            saving = control-cost
            margin = saving*budget.YEAR*1_000_000/(steps+n*carry.PLAIN)
            passed &= saving > 0
            print(name, "years, saved, %, speedup, overhead us, saved uncached",
                  *(round(t, 9) for t in (cost, saving, 100*saving/control,
                                         control/cost, margin, saving+price-uncached)))
    print("All six improvements", passed)


def run():
    left = axis(237377, 247389)
    right = axis(219468, 228725)
    pricing = high_checks(left, right)
    live = census(left[0], right[0])
    covariance()
    controls()
    certificate()
    budget.sign_checks(live, fresh=True, position_seed=20261222006, supply=PLAN)
    campaign(pricing, live)
    disjoint_control()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with arithmetic and inventory checks enabled")
    with localcontext() as context:
        context.prec = 60
        run()
