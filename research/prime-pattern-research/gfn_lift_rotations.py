"""Fixed-orbit sign identities versus signs of literal three on proved GFNs."""

from collections import Counter
from decimal import Decimal, ROUND_CEILING
from math import gcd, prod

from flint import fmpz
from gmpy2 import jacobi, mpz, powmod

from gfn_conjugate_spin import small_prime_proof
from gfn_early_sign import expected
from gfn_wave_bisect_price import PLANS, SLOW, YEAR
from prime_prefix_character import binary_rank, valuation
from structure import primes_through


def primaries(length, start):
    sieve = prod(primes_through(257))
    accepted = []
    trials = survivors = 0
    for d in range(start, 65536, 2):
        if d % 3 == 0:
            continue
        trials += 1
        base = 16*d
        p = base**length+1
        if gcd(p, sieve) != 1:
            continue
        survivors += 1
        if not fmpz(p).is_prime():
            continue
        assert small_prime_proof(p, base)
        root = expected(base, p, length.bit_length()-1)
        assert pow(3, (p-1)//(2*length), p) == root
        accepted.append((mpz(p), mpz(root), d))
        if len(accepted) == 192:
            print("Panel L, d range, trials, TF257, proved",
                  length, start, d, trials, survivors, len(accepted))
            return accepted
    raise AssertionError("short prime panel")


def starting_root(p, order, n):
    exponent, remainder = divmod(p-1, order*n)
    assert not remainder
    return powmod(3, exponent, p)


def sign_bit(y, p, verify=False):
    symbol = jacobi(1-y, p)
    assert symbol
    if verify:
        assert powmod(1-y, (p-1)//2, p) == symbol % p
    return int(symbol < 0)


def direct_columns(p, root, order, x, period):
    """Form the distinct samples at this level by running through the lifts."""
    values = []
    y = x
    step = powmod(x, order, p)
    for b in range(order):
        word = 0
        z = y
        for i in range(period):
            word |= sign_bit(z, p, verify=True) << i
            z = z*step % p
        assert z == y
        values.append(word)
        y = y*root % p
    assert y == x
    return values


def orbit(p, root, order, n, counts):
    x = starting_root(p, order, n)
    initial = x
    ones = (1 << n)-1
    columns = [ones]
    indices = set()
    period = n
    while period >= order:
        raw = direct_columns(p, root, order, x, period)
        counts["Euler"] += order*period
        mask = (1 << period)-1
        if period == n:
            v = valuation(raw[0], n)
            assert v >= 1
            folded = raw[0]
        else:
            folded = (folded ^ (folded >> period)) & mask
        stride = period//order
        for b, word in enumerate(raw):
            offset = b*stride
            rotated = ((folded >> offset) | (folded << (period-offset))) & mask
            assert rotated == word
            columns.append(word*(ones//mask))
            counts["columns"] += 1
        indices.update(range(stride, period+1, stride))
        observed = binary_rank(columns)-1
        predicted = sum(r > v+1 for r in indices)
        assert observed == predicted
        counts["cutoffs"] += 1
        counts["rank drop"] += observed < len(indices)
        radius = min(period, 1 << ((v+1).bit_length()-1))
        exists = radius >= stride
        assert exists == (observed < len(indices))
        if exists:
            answer = 0
            number = period//radius
            for b in range(0, order, order//number):
                answer ^= raw[b]
            assert answer == (mask if radius == v+1 else 0)
            counts["negative"] += bool(answer)
            counts["minimum terms"] += number
        else:
            y = powmod(initial, n//stride, p)
            z = y
            step = powmod(y, order, p)
            symbols = set()
            for _ in range(stride):
                symbols.add(sign_bit(z, p))
                z = z*step % p
            assert len(symbols) == 2
            counts["two signs"] += 1
        x = x*x % p
        period //= 2
    return v


def literal(panel, order, bits, levels):
    # A row is a word in the signs, starting with a separate constant.
    rows = []
    indices = set()
    n = 1 << bits
    for p, root, _ in panel:
        x = starting_root(p, order, n)
        row = 1
        for _ in range(levels):
            y = x
            for b in range(order):
                row = (row << 1) | sign_bit(y, p)
                y = y*root % p
            x = x*x % p
        rows.append(row)
    ranks = []
    for j in range(levels):
        period = n >> j
        assert period >= order
        stride = period//order
        indices.update(range(stride, period+1, stride))
        omit = order*(levels-j-1)
        observed = binary_rank([row >> omit for row in rows])-1
        predicted = len(indices)-int(stride == 1)
        ranks.append((observed, predicted))
    print("Literal lift bits, rank vs maximum", bits, ranks)
    return sum(top-actual for actual, top in ranks)


def lift_scan(panel, order):
    heights = Counter()
    depths = Counter()
    for p, root, _ in panel:
        first = 0
        for h in range(1, 7):
            size = 1 << h
            start = starting_root(p, order, size)
            assert powmod(start, size, p) == root
            step = powmod(start, order, p)
            z = start
            weight = 0
            for _ in range(size):
                weight += sign_bit(z, p)
                z = z*step % p
            assert z == start and weight % 2 == 0
            if 0 < weight < size:
                first = h
                break
            depths[h, bool(weight)] += 1
        heights[first] += 1
    print("First nonconstant lift height, 0 censored", sorted(heights.items()))
    print("Constant levels (height, negative)", sorted(depths.items()))


def side_data(d, p):
    factors = [q for q in primes_through(255) if d % q == 0]
    for q in factors:
        while d % q == 0:
            d //= q
    if d > 1:
        factors.append(d)
    assert all(fmpz(q).is_prime() for q in factors)
    passing = all(powmod(3, (p-1)//q, p) != 1 for q in factors)
    return prod(factors), passing


def short_words(p, order, sides, size):
    """Use the literal common witness separately at every position."""
    exponent = (p-1)//(order*size*sides)
    words = [0, 0, 0]
    for i in range(size):
        witness = powmod(3, 1+order*sides*i, p)
        y = powmod(witness, exponent, p)
        for k, power in enumerate((1, sides, 3)):
            words[k] |= sign_bit(powmod(y, power, p), p) << i
    return words


def joint_orbit(p, root, order, sides, counts):
    n = 512
    ones = (1 << n)-1
    initial = starting_root(p, order*sides, n)
    assert powmod(initial, sides, p) == starting_root(p, order, n)
    columns = [[], [], []]
    indices = set()
    period = n
    while period >= order:
        stride = period//order
        short = short_words(p, order, sides, stride)
        indices.update(range(stride, period+1, stride))
        for k, power in enumerate((1, sides, 3)):
            z = powmod(initial, power*(n//period), p)
            step = powmod(z, order*sides, p)
            assert powmod(step, period, p) == 1
            product = 0
            for _ in range(order):
                y = z
                word = 0
                for i in range(period):
                    word |= sign_bit(y, p) << i
                    y = y*step % p
                assert y == z
                columns[k].append(word*(ones//((1 << period)-1)))
                product ^= word
                z = z*root % p
            counts["direct signs"] += order*period
            assert product == short[k]*(((1 << period)-1)//((1 << stride)-1))
        mask = (1 << stride)-1
        for families in (2, 3):
            raw = [ones]
            for values in columns[:families]:
                raw.extend(values)
            rank = binary_rank(raw)-1
            projected = binary_rank([mask, *short[:families]])-1
            assert (rank == families*len(indices)) == (projected == families)
            assert projected*len(indices) <= rank <= families*len(indices)
            counts["panels", families] += 1
            counts["joint maximum", families] += projected == families
            separate = all(word not in (0, mask) for word in short[:families])
            counts["false separate", families] += separate and projected < families
        period //= 2


def mixed(panel, order, full):
    counts = Counter()
    heights = Counter()
    rows = []
    good = []
    for index, (p, root, d) in enumerate(panel):
        sides, passing = side_data(d, p)
        if index < 16:
            joint_orbit(p, root, order, sides, counts)
        height = 0
        for h in range(1, 7):
            size = 1 << h
            words = short_words(p, order, sides, size)
            if binary_rank([(1 << size)-1, *words]) == 4:
                height = h
                break
        heights[height] += 1
        y = starting_root(p, order*sides, 1 << full)
        row = 1
        for _ in range(4):
            for power in (1, sides, 3):
                z = powmod(y, power, p)
                for _ in range(order):
                    row = (row << 1) | sign_bit(z, p)
                    z = z*root % p
            y = y*y % p
        rows.append(row)
        if passing:
            good.append(row)
    print("Joint cutoffs", dict(counts))
    print("First full joint lift height, 0 censored", sorted(heights.items()))
    for label, group in (("all", rows), ("side pass", good)):
        print("Joint literal", label, len(group), "rank, maximum",
              binary_rank(group)-1, 3*(order+3*order//2))


def price():
    for plan, total in zip(PLANS[2:], ("112524.879600", "113642.206628"), strict=True):
        years = Decimal(total)
        per_step = plan.jobs*SLOW/YEAR
        target = int((years/100/per_step).to_integral_value(rounding=ROUND_CEILING))
        assert (target-1)*per_step < years/100 <= target*per_step
        print("Scenario, years per step, steps for 1%, necessary height",
              plan.case, round(per_step, 10), target, target-47)
        for h in (1, 2, 3, 6):
            steps = h+47
            saving = steps*per_step
            print("Uniform through height, years, percent, speedup, ns per raw sign",
                  h, round(saving, 9), round(100*saving/years, 10),
                  round(years/(years-saving), 10), round(steps*SLOW*10**9/2**24, 6))


def main():
    failures = 0
    for length, start in ((4, 10001), (8, 40001)):
        panel = primaries(length, start)
        order = 2*length
        full = 4*length-(order.bit_length()-1)
        counts = Counter()
        valuations = [orbit(p, root, order, 512, counts) for p, root, _ in panel[:8]]
        print("Valuations and orbit checks", valuations, dict(counts))
        lift_scan(panel, order)
        for bits in (full, full//2):
            levels = min(4, bits-order.bit_length()+2)
            failures += literal(panel, order, bits, levels)
        failures += literal(panel, order, 9, 11-order.bit_length())
        mixed(panel, order, full)
    print("Total literal rank deficit", failures)
    price()


if __name__ == "__main__":
    main()
