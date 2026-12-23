"""Folded signed norms, inert coordinate planes and recursive correction products."""

from collections import Counter
from fractions import Fraction
from itertools import product as pairs
from math import ceil, gcd, prod
from random import Random

from prime_norm_half_lottery_anchors import anchors, mask, unary
from prime_norm_half_lottery_euler import euler_section
from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_orbits import first as horizontal, second as vertical, sites
from prime_norm_half_lottery_relabel import binary_rank
from structure import primes_through


def bit(word, i):
    return (word >> i) & 1


def packed(positions):
    word = 0
    for i in positions:
        word ^= 1 << i
    return word


def indices(word):
    while word:
        power = word & -word
        yield power.bit_length()-1
        word ^= power


def cyclic_move(word, size, slope, offset):
    return packed((offset+slope*i) % size for i in indices(word))


def translated_tests():
    rng = Random(191)
    stats = Counter()
    for n, gap in pairs((7, 15, 31), (4, 8, 16, 32)):
        size = 4*(n+1)*gap
        for a in range(25):
            # Move the final slot to size-1. All exterior coefficients are free.
            occupied = mask(n) ^ anchors(n, a)
            word = rng.getrandbits(size)
            for j in range(n):
                if not bit(occupied, j):
                    word &= ~(1 << (size-1-j*gap))
            actual = packed(j for j in range(n) if bit(word, size-1-j*gap))
            transformed = pascal(word, size)
            selected = packed(j for j in indices(occupied) if bit(transformed, size-1-j*gap))
            solved = 0
            for j in indices(occupied):
                subsets = packed(i for i in range(j+1) if i & j == i)
                value = bit(selected, j) ^ ((solved & subsets).bit_count() & 1)
                solved |= value << j
            assert solved == actual
            stats["row masks"] += 1
            # A single free top coefficient is required by triangularity.
            top = occupied.bit_length()-1
            changed = pascal(word ^ (1 << (size-1-top*gap)), size)
            assert [j for j in indices(occupied)
                    if bit(changed ^ transformed, size-1-j*gap)] == [top]
            stats["ambiguities"] += 1
        for rows in (4, 8):
            if rows > gap:
                continue
            step = gap//rows
            slope = 51
            base = 7
            inverse = -pow(slope, -1, size) % size
            word = rng.getrandbits(size)
            moved = cyclic_move(word, size, inverse, size-1-inverse*base)
            hasse = pascal(moved, size)
            reduced = packed(i for i in range(size//step) if bit(hasse, step*i+step-1))
            decoded = pascal(reduced, size//step)
            for r, i in pairs(range(rows), range(n)):
                original = (base+step*slope*r+gap*i) % size
                position = (size-1-step*r+inverse*gap*i) % size
                assert bit(decoded, position//step) == bit(word, original)
                stats["packet slots"] += 1
    print("translation", dict(stats))


def physical_rows():
    n = 32767
    template = [i % 5 != 0 or i % 25 == 0 for i in range(3025)]
    template = [v and (i % 11 != 0 or i % 121 == 0) for i, v in enumerate(template)]
    counts = Counter()
    score = sum(template[i % 3025] for i in range(n))
    for i in range(3025):
        counts[score] += 1
        score += template[(i+n) % 3025]-template[i]
    alone = [n-anchors(n, i).bit_count() for i in range(25)]
    # Unshifted measurement indices needed to invert all positions in this interval.
    closure = set(range(401408, 401408+n))
    for j in range(19):
        closure.update({i | (1 << j) for i in closure})
    print("physical row", min(alone), max(alone), "two primes", dict(sorted(counts.items())),
          "unshifted high closure", len(closure), "packet bits", 1024*(1 << 19))


def divide(dividend, divisor):
    quotient = 0
    while dividend.bit_length() >= divisor.bit_length():
        shift = dividend.bit_length()-divisor.bit_length()
        quotient ^= 1 << shift
        dividend ^= divisor << shift
    return quotient, dividend


def substitute(poly, stride):
    return packed(i*stride for i in indices(poly))


def modulus(size, primes):
    """Phi_D(Y^(size/D)) over the binary field for squarefree odd D."""
    d = prod(primes)
    phi = 3
    for p in primes:
        phi, rem = divide(substitute(phi, p), phi)
        assert not rem
    result = substitute(phi, size//d)
    assert result.bit_length()-1 == (size//d)*prod(p-1 for p in primes)
    assert not divide((1 << size) | 1, result)[1]
    return result


def reduce_product(left, right, mod):
    a = divide(packed(left), mod)[1]
    b = divide(packed(right), mod)[1]
    raw = 0
    for i in indices(a):
        raw ^= b << i
    return divide(raw, mod)[1]


def lift_size(lower, primes):
    d = prod(primes)
    cofactor = (lower+d-1)//d
    while gcd(cofactor, d) > 1:
        cofactor += 1
    return d*cofactor


def project(word, size, primes, constant):
    """XOR the value at label zero into every position on the same p-line."""
    for p in primes:
        period = size//p
        assert period % p
        run = mask(size)//mask(period)
        origin = -constant*pow(96, -1, p) % p
        for j in range(origin, size, p):
            if bit(word, j):
                word ^= run << (j % period)
    return word


def scaled(xs, ys, scale):
    square = scale*scale
    a = -4*pow(96, -1, square) % square
    b = -27*pow(96, -1, square) % square
    left = [(x-a)//square for x in xs if x % square == a]
    right = [(y-b)//square for y in ys if y % square == b]
    return left, right, a+b


def recover_product(xs, ys, limit, lower, scale, primes, children, stats):
    """One projected product. Query a completed child only on an omitted plane."""
    left, right, offset = scaled(xs, ys, scale)
    square = scale*scale
    constant = (96*offset+31)//square
    assert constant*square == 96*offset+31
    last = (2*limit-offset)//square
    size = lift_size(max(lower, 1) if scale == 1 else max(1, last+1), primes)
    mod = modulus(size, primes)
    remainder = reduce_product(left, right, mod)
    direct = packed((x+y) % size for x in left for y in right)
    compressed = project(remainder, size, primes, constant)
    assert compressed == project(direct, size, primes, constant)
    planes = 0
    for j in range(size):
        applicable = [p for p in primes if (96*j+constant) % p == 0]
        if not applicable:
            continue
        answers = []
        for p in applicable:
            # The ordered cascade reuses the first level for a different prime.
            child_scale = scale*p if scale*p in children else p
            assert child_scale == scale*p or scale % p
            child, origin = children[child_scale]
            value = 0
            for k in range(j, last+1, size):
                slot, rest = divmod(offset+square*k-origin, child_scale**2)
                if not rest and slot >= 0:
                    value ^= bit(child, slot)
            answers.append(value)
            assert value == bit(direct, j)
            stats["plane reads"] += 1
        assert len(set(answers)) == 1
        stats["intersections"] += int(len(answers) > 1)
        planes |= answers[0] << j
    answer = project(remainder ^ planes, size, primes, constant) ^ planes
    assert answer == direct
    stats["products"] += 1
    stats["compared"] += size
    stats["zero fill errors"] += (direct ^ compressed).bit_count()
    if scale == 1 and lower > limit:
        first = 2*limit-lower+1
        assert size > limit and 2*limit-first < size
        core = mask(limit+1) ^ mask(first)
        stats["core correction needed"] += ((answer ^ compressed) & core).bit_count()
        assert answer & core == euler_section(limit) & core
    return answer, offset


def cascade(xs, ys, limit, lower, primes, depth, stats):
    children = {}
    for i in reversed(range(len(primes))):
        p = primes[i]
        for d in range(depth, 0, -1):
            scale = p**d
            active = primes[i+1:] if d == depth else primes[i:]
            children[scale] = recover_product(xs, ys, limit, lower, scale, active, children, stats)
    return recover_product(xs, ys, limit, lower, 1, primes, children, stats)[0]


def intersections():
    primes = (5, 11)
    stats = Counter()
    for limit in (2047, 5696):
        xs, ys = unary(limit)
        lower = 2*limit-9*limit//10+1
        ordinary = cascade(xs, ys, limit, lower, primes, 3, Counter())
        scales = {1}
        for scale in range(1, 61):
            if scale in scales:
                scales.update(scale*p for p in primes)
        children = {}
        for scale in sorted(scales, reverse=True):
            active = primes if scale <= 60 else ()
            children[scale] = recover_product(xs, ys, limit, lower, scale, active, children, stats)
        assert children[1][0] == ordinary
        stats["joint ones"] += children[55][0].bit_count()
    assert stats["joint ones"]
    for size in (55, 110):
        degree = modulus(size, primes).bit_length()-1
        images = [project(1 << i, size, primes, 31) for i in range(size)]
        assert binary_rank(images) == degree
        stats["rank"] += degree
    print("joint scales", dict(stats))


def square_guard(xs, ys, limit, lower, stats):
    size = 25*((lower+24)//25)
    if size % 125 == 0:
        size += 25
    step = size//25
    mod = mask(size)//mask(step)
    remainder = reduce_product(xs, ys, mod)
    direct = packed((x+y) % size for x in xs for y in ys)
    for start in range(step):
        slots = list(range(start, size, step))
        zeros = [x for x in slots if (96*x+31) % 5 == 0 and (96*x+31) % 25]
        assert len(zeros) == 4 and all(not bit(direct, x) for x in zeros)
        if bit(remainder, zeros[0]):
            remainder ^= mod << start
    assert remainder == direct
    stats["square guard bits"] += size


def products():
    stats = Counter()
    for limit in (96, 255, 511, 1024, 2047):
        xs, ys = unary(limit)
        first = 9*limit//10
        lower = 2*limit-first+1
        raw = packed(x+y for x in xs for y in ys)
        assert raw & mask(limit+1) == euler_section(limit)
        stats["Euler coefficients"] += limit+1
        omitted = packed(x+y for x in xs[:-1] for y in ys)
        stats["missing edge"] += (raw ^ omitted).bit_count()
        for q in (limit+1, limit+3, limit+7):
            folded = packed((x+y) % q for x in xs for y in ys)
            stats["alias errors"] += ((raw ^ folded) & (mask(limit+1) ^ mask(first))).bit_count()
        square_guard(xs, ys, limit, lower, stats)
        for primes in ((), (5,), (11,), (5, 11), (5, 11, 17)):
            plain = cascade(xs, ys, limit, lower, primes, 1, stats)
            deeper = cascade(xs, ys, limit, lower, primes, 3, stats)
            assert plain == deeper
    print("inert products", dict(stats))


def constructive_ambiguity():
    # A p-line containing one square multiple and four unit labels.
    size = 5*32
    mod = modulus(size, (5,))
    for start in range(32):
        line = list(range(start, size, 32))
        if not any((96*i+31) % 25 == 0 for i in line):
            continue
        assert all((96*i+31) % 5 or (96*i+31) % 25 == 0 for i in line)
        assert divide(packed(line), mod)[1] == 0
        print("generic anchor ambiguity", line)
        break
    else:
        raise AssertionError("no square-multiple line")


def cost(primes):
    """Round each nonnegative summand down at 96 fractional bits."""
    scale = 1 << 96
    alpha = smooth = scale
    once = repeat = 0
    max_bits = 0
    for k, p in enumerate(primes, 1):
        max_bits += p.bit_length()
        alpha = alpha*(p-1)//p
        once = once*(p-1)//p+scale//(p*p)
        repeat = repeat*(p-1)//p+scale//(p*(p+1))+scale//((p+1)*p**16)
        smooth = smooth*p//(p+1)
        if k in (1, 2, 4, 10, 64, 1024, len(primes)):
            base = 1867761*alpha
            costs = [Fraction(base+3473393*b, 4*scale) for b in (once, repeat, smooth-alpha)]
            print("screen", k, p, "bits below", max_bits, "fraction", round(alpha/scale, 9),
                  "units", [round(float(c), 6) for c in costs])
    assert max_bits < 1 << 22
    assert 4*len(primes)*1_000_000 < scale//(1 << 48)
    bound = Fraction(alpha, scale)*Fraction(1867761, 4)
    for j in range(22, 29):
        bound *= 1-Fraction(2, j)
    bound *= 1-Fraction(332192800, 29*(1 << 29))
    bound -= Fraction(1, 1 << 64)
    print("floor in ordinary units F", float(bound), "rounded down", int(bound))
    return max_bits, alpha, scale


def guard_control():
    limit = 10_000_000
    guards = (5, 11, 17, 23)
    turns = (-2, -1, 1, 2)
    period = prod(guards)
    stats = Counter()
    for target in range(9_000_000, 9_000_032):
        lower = (2*limit-target)//3+1
        base = 0
        for p, turn in zip(guards, turns):
            residue = -(96*target+31)*pow(96*turn, -1, p) % p
            cofactor = period//p
            base += residue*cofactor*pow(cofactor, -1, p)
        start = lower+(base-lower) % period
        answer = len(list(sites(target))) % 2
        stats["true marks"] += answer

        def alias(turn, q):
            return sum(horizontal(x, e) <= limit and vertical(y) <= limit
                       for x, y, e in sites(target+turn*q))

        stats["unguarded changed"] += sum(alias(j, lower) for j in turns) % 2
        for t in range(16):
            q = start+t*period
            assert 0 <= target-2*q and target+2*q <= 2*limit
            bad = []
            for p, j in zip(guards, turns):
                label = 96*(target+j*q)+31
                assert label % p == 0
                if label % (p*p) == 0:
                    bad.append(j)
            if bad:
                stats["rejected lifts"] += 1
                stats["bad lift changed"] += sum(alias(j, q) for j in bad) % 2
                continue
            assert all(alias(j, q) == 0 for j in turns)
            stats["guarded"] += 1
            break
        else:
            raise AssertionError("no guard lift")
    print("guarded toys", dict(stats))


def integrated():
    """Choose the modulus on the screened turns, then evaluate the signed product."""
    stats = Counter()
    guards = (5, 17, 23, 29)
    for limit in (600, 1200, 2400):
        xs, ys = unary(limit)
        initial = 17*limit//20
        slots = [t for t in range(initial, limit+1)
                 if gcd(96*t+31, 11*prod(guards)) == 1]
        matches = 0
        for q in range(11, initial, 11):
            if q % 121 == 0 or 2*q <= 2*limit-initial:
                continue
            candidates = []
            for target in slots:
                aliases = (96*(target-q)+31, 96*(target+q)+31)
                if all(any(v % p == 0 and v % (p*p) for p in guards) for v in aliases):
                    candidates.append(target)
            if len(candidates) < 2:
                continue
            answer = cascade(xs, ys, limit, q, (11,), 3, stats)
            omitted = project(answer, q, (11,), 31)
            for target in candidates:
                value = len(list(sites(target))) % 2
                assert value == bit(answer, target % q)
                stats["combined slots"] += 1
                stats["marks"] += value
                stats["omitted changed"] += value != bit(omitted, target % q)
            matches += 1
        assert matches
        stats["guarded periods"] += matches
    print("combined", dict(stats))


def distance_factors(distance):
    # (2^25-1) = 31*601*1801. The distance is no larger than 1023.
    factors = {31, 601, 1801}
    for p in primes_through(distance):
        if p > 3 and distance % p == 0:
            factors.add(p)
    return factors


def fixed_guards(screen, scale, density, rate, bits):
    """Count aliases left with q=1 modulo all inert prime squares."""
    n = 32767
    rows = 1024
    mean = Fraction(0)
    variance = Fraction(0)
    for turn, multiplicity in ((1, 8), (5, 1)):
        def local(p):
            if p % 3 != 2 or not turn % p:
                return 1, 0, p-1
            return 2*p-1, 1, (p-1)**2

        factor = scale
        for p in screen:
            a, b, den = local(p)
            gain = p*a*a+p*p*b*b
            factor += (factor*gain+den*den-1)//(den*den)
        cross = Fraction(0)
        for v in range(1, rows):
            gap = v*((1 << 25)-1)
            bound = Fraction(1)
            for p in distance_factors(v):
                a, b, den = local(p)
                high = p**4*b*b if gap % (p*p) == 0 else 0
                bound *= 1+Fraction(p*p*a*a+high, den*den)
            cross += 2*(rows-v)*(bound-1)
        prob = density*rate*(Fraction(5, 4) if turn == 5 else 1)
        mean += multiplicity*rows*n*prob
        variance += multiplicity*prob**2*(rows*n*Fraction(factor, scale)+cross/4)
    cap = 11_200_000
    assert 29*cap+2*bits+32+100 < 332_192_781
    loss = 2*9*variance/(cap-mean)**2+Fraction(1, 1 << 120)
    print("fixed small guards", float(mean), "variance", float(9*variance), "loss", float(loss))
    assert loss < Fraction(1, 100)


def guarded_price(screen, inert, bits, alpha, scale):
    rows = 1024
    n = 32767
    rho = scale
    for p in screen:
        rho = (rho*(p-1)+p-1)//p
    density = Fraction(rho, scale)
    mean = density*n*rows
    cross_max = max(prod(1+Fraction(p, p-1)**2 for p in distance_factors(v))-1
                    for v in range(1, rows))
    variance = Fraction(1285, 1000)*mean+rows*(rows-1)*density**2*cross_max/4
    cap = 3_800_000
    loss = 2*variance/(cap-mean)**2+Fraction(1, 1 << 120)
    assert loss < Fraction(12, 10000)
    print("packet mean upper", float(mean), "cross factor", float(cross_max),
          "variance upper", float(variance), "two-cap loss", float(loss))
    assert (1 << 25)-1 == 31*601*1801
    # Use the two-endpoint error sqrt(y) log y at powers of two.
    supply = Fraction((1 << 29)-(1 << 25), 2*21)-(24000+6000)*21
    print("guard prime supply above", int(supply))
    all_rate = Fraction(alpha+len(inert), scale)
    fixed_guards(screen, scale, density, all_rate, bits)
    assert inert[:2] == [5, 11]
    for count, aliases, q, rate, products in (
        (2, 2, Fraction("233470.125"), Fraction(8, 11), 1),
        (2, 4, Fraction("155646.75"), Fraction(8, 11), 2),
        (len(inert), 9, Fraction("86834.825"), all_rate, 2),
    ):
        need = ceil(cap*rate*(Fraction(37, 4) if aliases == 9 else 4))
        budget = 2*bits+29*need
        assert need < supply and budget+32+100 < 332_192_781
        assert need < 1 << 25
        retained = smooth = scale
        repeat = 0
        for p in inert[count:]:
            retained = retained*(p-1)//p
            smooth = smooth*p//(p+1)
            repeat = repeat*(p-1)//p+scale//(p*(p+1))+scale//((p+1)*p**16)
        units = [(products*q*retained+Fraction("868348.25")*v)/scale
                 for v in (repeat, smooth-retained)]
        print("guards", aliases, "need", need, "bits", budget,
              "lift mask bytes", (need+8)//8,
              "both packets", [round(float(u), 6) for u in units],
              "ratio vs 496770", float(units[0]/496770))
        if aliases == 2:
            third_bits = sum(p.bit_length() for p in inert[count:])
            assert budget+third_bits+32+100 < 332_192_781
            print("random lifts", third_bits, "combined bits", budget+third_bits,
                  "eligible terms per query below", float(4*(Fraction(scale, smooth)-1)))


def corner_lifts():
    stats = Counter()
    directions = (5, 11, 17)
    for subset in range(1, 8):
        chosen = [directions[j] for j in indices(subset)]
        d = prod(chosen)
        # q=d*z. Holding q=p mod p^2 fixes z modulo d.
        z0 = next(z for z in range(d) if all((d//p)*z % p == 1 for p in chosen))
        for target in range(24):
            label = 96*target+31
            if gcd(label, d) != 1:
                continue
            first = -label*pow(96*z0, -1, d) % d
            possible = [first+k*d for k in range(-2, 2)
                        if -7*d <= 4*(first+k*d) < 8*d]
            observed = Counter()
            for t in range(d):
                z = z0+d*t
                lift = -label*pow(96*z, -1, d*d) % (d*d)
                assert lift % d == first
                observed[lift] += 1
                stats["lifts"] += 1
            assert len(observed) == d
            assert all(observed[h % (d*d)] == 1 for h in possible)
            stats["positions"] += len(possible)
    print("corner checks", dict(stats))


def prefix_search(primes, m, total):
    """Report all nonempty prime subsets with an eligible ordinary position."""
    low, high = -(7*total//4), 2*total-1
    targets = [-31*pow(96*m, -1, p*p) % (p*p) for p in primes]
    found = set()
    visits = Counter()

    def visit(level, value, modulus, selected):
        visits[level] += 1
        first = low+(value-low) % modulus
        if first > high:
            return
        if level == len(primes):
            if selected > 1:
                assert first+modulus > high
                found.add((selected, first))
            return
        p = primes[level]
        for residue, step, multiplier in ((0, p, 1), (targets[level], p*p, p)):
            jump = (residue-value)*pow(modulus, -1, step) % step
            visit(level+1, value+modulus*jump, modulus*step, selected*multiplier)

    visit(0, 0, 1, 1)
    prefix = 1
    for i, p in enumerate(primes):
        if prefix*prefix < total:
            assert visits[i+1] == 1 << (i+1)
        prefix *= p
    return found, sum(visits.values())


def pruning(inert):
    rng = Random(191)
    for k in (6, 9, 12):
        primes = inert[2:k+2][::-1]
        total = prod(primes)
        visits, counts = [], []
        for repetition in range(9):
            root = 0
            for p in primes:
                digit = rng.randrange(p) if repetition else 0
                complementary = total*total//(p*p)
                residue = (1+p*digit)*pow(total//p, -1, p*p)
                root += complementary*residue*pow(complementary, -1, p*p)
            m = 4*total**4+root % (total*total)
            q = total*m
            start, last = 7*total**5, 15*total**5-1
            found, nodes = prefix_search(primes, m, total)
            expected = set()
            for subset in range(1, 1 << k):
                d = prod(primes[i] for i in indices(subset))
                residue = -(96*start+31)*pow(96*(q//d), -1, d*d) % (d*d)
                for h in (residue, residue-d*d):
                    if 0 <= start+h*(q//d) <= last:
                        expected.add((d, h*(total//d)))
            assert expected == found
            visits.append(nodes)
            counts.append(len(found))
        print("prefix", k, "fixed", visits[0], counts[0], "random totals",
              sum(visits[1:]), sum(counts[1:]), "full nodes", (1 << (k+1))-1)
    chosen = inert[2:]
    upper = sum(p.bit_length() for p in chosen)
    lower = upper-len(chosen)
    assert max(chosen) < 1 << 22 and 2*22*66912 < lower
    assert 61**30*(1 << 22) > 100**30 and 161**16 < 100**16*(1 << 11)
    exponent = max(Fraction(upper, 30), len(chosen)-Fraction(5*lower, 16*22))
    assert 2*len(chosen)+1 < 1 << 19
    print("prefix physical", lower, upper, "lower 66912, upper", ceil(exponent+19+Fraction(2, 30)))


if __name__ == "__main__":
    translated_tests()
    physical_rows()
    products()
    intersections()
    constructive_ambiguity()
    screen = primes_through((1 << 22)+1)[2:]
    inert = [p for p in screen if p % 3 == 2]
    price = cost(inert)
    guard_control()
    integrated()
    guarded_price(screen, inert, *price)
    corner_lifts()
    pruning(inert)
