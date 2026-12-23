"""Integer checks for the paired real signs on a ternary norm window."""

from collections import Counter
from itertools import combinations
from math import comb, gcd, isqrt
from random import Random

from prime_norm_half_jump import first, positive, rank, second
from prime_norm_window_ternary import axis, square_root
from prime_norm_window_directions import valuation


def minus(index, modulus):
    """Negative sign of zeta^(-index/2) (1+zeta^index), modular half."""
    index %= modulus
    half = (index+modulus*(index % 2))//2
    return int(modulus < 4*half < 3*modulus)


def pair(size, w, modulus):
    return minus(size+w, modulus) ^ minus(size-w, modulus)


def centered(x, modulus):
    return (x+modulus//2) % modulus - modulus//2


def boundaries():
    stats = Counter()
    for depth in range(2, 9):
        modulus = 3**depth
        lower = modulus//3
        inverse = pow(2, -1, modulus)
        for size in (4, 16, 64, 256):
            if 2*size >= modulus:
                continue
            for w in range(modulus):
                original = 0
                for signed in (w, -w):
                    root = centered((signed-inverse)*inverse, modulus)
                    hit = int(-size//2 <= root < size//2)
                    index = (root+inverse) % modulus
                    left = minus(size//2+index, modulus)
                    right = minus(size//2-index, modulus)
                    assert left ^ right == hit
                    original += hit
                    stats["root tests"] += 1
                merged = pair(size, w, modulus)
                assert original == merged == (abs(2*w-modulus) < 2*size)
                stats["hits"] += merged
                stats["lost orientation"] += merged != (
                    abs(2*centered(w, modulus)-modulus) < 2*size)
                if w % 3 != 1 or w >= lower:
                    continue
                fixed = field = 0
                for j in range(3):
                    fixed ^= pair(size, w+j*lower, modulus)
                    unit = 1+j*lower
                    field ^= pair(size*unit, w*unit, modulus)
                assert fixed == pair(size, w, lower)
                nonunit = size-w
                assert field == minus(size+w, lower) ^ minus(nonunit, modulus)
                stats["triples"] += 1
                stats["norm sign flip"] += field != fixed
                stats["zero exponent"] += nonunit == 0
    assert stats["lost orientation"] and stats["norm sign flip"] and stats["zero exponent"]
    print("boundaries", dict(stats))


def normalized(target, t, depth):
    modulus = 3**depth
    root = square_root(32*target+31-3*(16*t+3)**2, depth)
    return root*pow(4, -1, modulus) % modulus


def quotient(word, length):
    """Two differences per ternary triple, kernel the lower sign words."""
    third = length//3
    mask = (1 << third)-1
    top = word >> (2*third)
    return ((word & mask) ^ top) | ((((word >> third) & mask) ^ top) << third)


def signatures():
    stats = Counter()
    for depth in range(1, 7):
        modulus = 3**depth
        order = modulus//3
        # Enumerating all multipliers 1 mod 3 keeps each triple contiguous by thirds.
        columns = [sum(minus(j*a, modulus) << i
                       for i, a in enumerate(range(1, modulus, 3)))
                   for j in range(modulus)]
        assert rank(columns[2::3]) == order
        stats["unit rank"] += order
        if depth == 1:
            continue
        size = 4 if depth < 4 else 16
        free = range(-size//8, -size//8+size//4)
        prefixes = []
        whole = []
        for target in range(0, modulus, 3):
            word = primitive = 0
            for t in free:
                w = normalized(target, t, depth)
                primary = columns[(size+w) % modulus]
                word ^= primary ^ columns[(size-w) % modulus]
                primitive ^= primary
            top = quotient(word, order)
            assert top == quotient(primitive, order)
            prefixes.append(top)
            whole.append(word)
            stats["targets"] += 1
        assert len(set(prefixes)) == order and all(prefixes)
        assert rank(prefixes) == 2*order//3
        third = order//3
        for i in range(third):
            assert prefixes[i] ^ prefixes[i+third] ^ prefixes[i+2*third] == 0
            stats["complete target triples"] += 1
            stats["unprojected nonzero"] += bool(whole[i] ^ whole[i+third] ^ whole[i+2*third])
    print("signatures", dict(stats))


def rectangle_counts():
    stats = Counter()
    example = None
    for size, depth in ((16, 6), (64, 8), (256, 12), (512, 12)):
        modulus = 3**depth
        normal = {first(r) for r in axis(size, 2)}
        free = axis(size, 8)
        counts = Counter(g+second(t) for g in normal for t in free)
        folded = Counter()
        for energy, count in counts.items():
            folded[energy % (modulus//3)] += count
        start = 3*((size**2+11)//12)
        stop = size**2//3
        reference = positive(32*stop+31)
        step = 3*max(1, (stop-start)//384)
        for target in range(start, stop+1, step):
            assert counts[target] == reference[32*target+31]
            assert target < modulus//3
            exact = lower = clipped = 0
            projected = set()
            for t in free:
                w = normalized(target, t, depth)
                bit = pair(size, w, modulus)
                assert bit == int(target-second(t) in normal)
                exact += bit
                stats["sites"] += 1
                stats["omitted factor"] += bit != minus(size+w, modulus)
                projected.add(w % (modulus//3))
                reduced = modulus//3
                lower += pair(size, w, reduced)
                # The downward projection retains the individual energy clips.
                if second(t) <= target:
                    for sign in (1, -1):
                        r = centered((2*sign*w-1)*pow(4, -1, reduced), reduced)
                        if first(r) <= target:
                            clipped += 1
            assert clipped == exact == counts[target]
            assert lower == folded[target]
            assert len(projected) == len(free)
            stats["addresses"] += 1
            stats["exact hits"] += exact
            stats["repeated hits"] += exact > 1
            if (exact-lower) % 2:
                stats["wrong lower parity"] += 1
                if example is None:
                    example = (size, depth, target, exact, lower)
    assert example and stats["omitted factor"] and stats["repeated hits"]
    print("rectangles", dict(stats), "first alias", example)


def clipped_axis(start, stop, power):
    """Return the offset, first index and length for Y divisible by power."""
    offset = -3*pow(16, -1, power) % power
    first_index = -((offset-start)//power)
    limit = -((offset-stop)//power)
    return offset, first_index, limit-first_index


def unmatched(start, stop, depth):
    """One interval per nonzero square stratum, followed by the zero case."""
    power = 1
    for valuation in range(depth//2):
        offset, a, length = clipped_axis(start, stop, power)
        n = 3**(depth-1-2*valuation)
        d = (16*offset+3)//power
        r = length % n
        delta = (-d*pow(8, -1, n)-2*a-r+1) % n
        low = a+max(0, delta+r-n)
        high = a+min(r, delta)
        hole = (-d) % 3
        yield offset, power, low, high, hole
        power *= 3
    offset, a, length = clipped_axis(start, stop, power)
    if length % 2:
        yield offset, power, a, a+1, None


def descriptors():
    rng = Random(233)
    stats = Counter()
    for depth in range(1, 12):
        modulus = 3**depth
        for index in range(48):
            target = 3*rng.randrange(max(1, modulus//3))
            start = rng.randrange(-1000, 1000)
            length = rng.randrange(384)
            if index < 4:
                length = (0, 1, min(2*modulus, 513), 729)[index]
            stop = start+length
            parity = Counter(normalized(target, t, depth) for t in range(start, stop))
            tally = 0
            observed = set()
            for offset, power, low, high, hole in unmatched(start, stop, depth):
                hits = high-low
                if hole is not None:
                    hits -= (high-1-hole)//3 - (low-1-hole)//3
                tally += hits
                for u in range(low, high):
                    if u % 3 == hole:
                        continue
                    t = offset+power*u
                    assert start <= t < stop
                    observed.add(normalized(target, t, depth))
                stats["arcs"] += hole is not None
                stats["singular"] += hole is None
            assert tally == len(observed)
            assert observed == {w for w, count in parity.items() if count % 2}
            stats["intervals"] += 1
            stats["enumerated"] += length
            stats["odd"] += tally
        if depth > 9:
            continue
        for h in range(depth//2):
            base = 3**(2*h+2)
            size = 16
            w0 = normalized(0, (3**h-3)*pow(16, -1, base) % base, 2*h+2)
            values = {normalized(0, t, depth) for t in range(modulus//3)
                      if (16*t+3) % (3**(h+1)) in (3**h, 2*3**h)}
            assert values == set(range(w0, modulus, base))
            assert sum(pair(size, w, modulus) for w in values) % 2 == pair(size, w0, base)
            stats["collapsed strata"] += 1
    print("descriptors", dict(stats))



def factorial_order(r):
    out = 0
    while r:
        r //= 3
        out += r
    return out


def cap_order(x, precision):
    return precision if x == 0 else min(precision, valuation(x, 3))


def walk(y, w, size, step, geometric, order, precision):
    x = x0 = size+w
    for _ in range(order+1):
        u = (x-x0)//3
        yield square_root(y*y-32*w*u-48*u*u, precision)
        x = (x*(1+step) if geometric else x+step) % 3**(precision+1)


def differences():
    stats = Counter()
    orders = (1, 2, 3, 5, 9, 14, 27, 41, 81, 122)
    for y, w, size in ((1, 7, 16), (4, 10, 64), (-2, 1, 256)):
        for precision in (18, 71, 234):
            for e in (1, 2, 5):
                for direction in (1, -2, -5):
                    for geometric in (False, True):
                        step = direction*3**(e+1)
                        values = list(walk(y, w, size, step, geometric, max(orders), precision))
                        for r in (*orders, 6):
                            diff = sum((-1)**(r-i)*comb(r, i)*values[i] for i in range(r+1))
                            prediction = min(precision, r*e+factorial_order(r))
                            measured = cap_order(diff, precision)
                            if r == 6:
                                stats["Lucas control"] += measured > prediction
                                continue
                            assert measured == prediction
                            stats["orders"] += 1
                            stats["truncated"] += prediction == precision
                        for i, j in combinations((1, 2, 3, 4, 6, 9, 11, 12, 18, 27), 2):
                            divisor = gcd(i, j)
                            numerator = j*(values[i]-values[0])-i*(values[j]-values[0])
                            measured = cap_order(numerator//divisor, precision)
                            expected = 2*e+valuation(i*j*(j-i)//divisor, 3)
                            assert measured == min(precision, expected)
                            stats["triples"] += 1
                            stats["gcd control"] += measured != cap_order(numerator, precision)
    assert stats["Lucas control"] and stats["gcd control"]
    print("differences", dict(stats))


def physical():
    from prime_cube_compact import LOG_HI, LOG_LO, log_interval

    n = 104795162
    m = 166096402
    log3lo, log3hi = log_interval(2)
    assert 2**1000 < 3**631
    for cap in (16, 17):
        choices = sorted({r for a in range(cap+1) for r in (3**a, (3**a+1)//2)})
        intervals = []
        upper = n-2
        for r in choices[1:]:
            fact = factorial_order(r)
            if cap == 16:
                last = (4*n-6-r)//(2*r)
                first = (1000*n+631*(r+1))//(1000*r)+1
            else:
                last = (2*n-3-fact)//r
                first = (1000*(n-fact)+631*(r+1))//(1000*r)+1
            last = min(last, upper)
            if last < 1 or first > last:
                continue
            intervals.append((r, first, last))
        # On each e interval the maximal available r is constant.
        low = 1
        longest = largest_jump = 0
        for r, first, last in reversed(intervals):
            if last < low:
                continue
            for e in (low, last):
                increased = max(e, first)
                value = r*increased+factorial_order(r)
                assert 1000*value > 1000*n+631*(r+1)
                assert value < 2*n-2
                largest_jump = max(largest_jump, increased-e)
                longest = max(longest, r*3**(increased-e))
            low = last+1
        assert low == n-1
        assert largest_jump <= 3 and longest <= 3**(19 if cap == 16 else 17)
        print("common", cap, "ranges", len(intervals), "jump", largest_jump, "run", longest)
    d = (n-2)//6
    e, h = 4*d+2, 2*d-2
    assert n == 6*d+2 and 2*e-n-h == 4 and 2*e+2*h == 2*n-4
    assert (n-e)*log3lo > 83*LOG_HI
    assert 13**1000 < 2**3701
    assert (1000*(m-221461861)-3701)*LOG_HI+1000*h*log3lo > 0
    assert (1000*(m-221461862)-3700)*LOG_LO+1000*h*log3hi < 0
    assert 13**10 > 2**37
    assert 12*3**17 < 2**31
    print("mixed E", e, "H exponent", h, "expanded log2 floor", 221461861)



def right_hand_sides(delta, modulus, free):
    low = min(second(t) for t in free)
    high = max(second(t) for t in free)
    for i in range(-3, 4):
        rhs = delta+i*modulus
        if low-high <= rhs <= high-low:
            assert rhs % 3 == 0 and rhs
            yield rhs//3


def overlaps():
    stats = Counter()
    rng = Random(1233)
    example = None
    for size, depth in ((16, 6), (64, 8), (128, 9), (256, 12), (512, 12)):
        modulus = 3**depth
        third = modulus//3
        free = axis(size, 8)
        addresses = sorted(rng.sample(range(0, third, 3), 24))
        sets = [{normalized(tgt, t, depth) % third for t in free} for tgt in addresses]
        for i, j in combinations(range(len(sets)), 2):
            count = len(sets[i] & sets[j])
            predicted = 0
            for rhs in right_hand_sides(addresses[i]-addresses[j], third, free):
                divisors = set()
                for d in range(1, isqrt(abs(rhs))+1):
                    if rhs % d == 0:
                        divisors.update((d, abs(rhs)//d))
                for d in divisors:
                    for distance in (d, -d):
                        total, rem = divmod(rhs//distance-3, 8)
                        t, odd = divmod(total+distance, 2)
                        if not rem and not odd and t in free and t-distance in free:
                            predicted += 1
                stats["right sides"] += 1
            assert predicted == count
            stats["target pairs"] += 1
            stats["common triples"] += count
        energies = [(first(r), second(t)) for r in axis(size, 2) for t in free]
        for target in range(3*((size**2+11)//12), size**2//3+1, 3*max(1, size**2//432)):
            exact = sum(g+f == target for g, f in energies)
            rect = [g+f for g, f in energies if g <= target and f <= target]
            assert sum((x-target) % third == 0 for x in rect) == exact
            assert sum((g+f-target) % (2*third) == 0 for g, f in energies) == exact
            ninth = third//3
            tallies = [sum((x-target) % (d*ninth) == 0 for x in rect) for d in (1, 2, 4)]
            assert tallies[2] == exact
            stats["clipped cases"] += 1
            stats["ninth misses"] += (tallies[0]-exact) % 2
            stats["ninth parity misses"] += (tallies[1]-exact) % 2
            if (tallies[1]-exact) % 2 and example is None:
                example = size, depth, target, exact, tallies
    assert example and stats["common triples"]
    print("overlaps", dict(stats), "first double miss", example)



def schedule_checks():
    """Exhaust all normalized steps on tiny projected ternary orbits."""
    stats = Counter()
    for size, depth in ((16, 6), (64, 8)):
        modulus = 3**depth
        third = modulus//3
        for target in range(0, 48, 3):
            x = [(size+normalized(target, t, depth)) % modulus for t in axis(size, 8)]
            units = {j % third for j, t in zip(x, axis(size, 8), strict=True) if t % 3}
            support = {j % third for j in x}
            assert len(support) == len(x)
            for geometric in (False, True):
                for step in range(0, third, 3):
                    def move(j):
                        return (j*(1+step) if geometric else j+step) % third

                    if step % 9:
                        # Count changes forced even when adjacent nonzero
                        # triples have optimally chosen lift parities.
                        changes = 2*sum(move(j) not in support for j in support)
                        assert changes >= 2*len(units)
                        stats["missing classes"] += 1
                    else:
                        for j in units:
                            run = 1
                            k = move(j)
                            while k != j and k in units:
                                run += 1
                                k = move(k)
                            stats["wrapped"] += k == j
                            stats["max run"] = max(stats["max run"], run)
                            if step and valuation(step, 3) < depth//2:
                                assert k != j
                                stats["nonconstant"] += 1
    assert stats["wrapped"] and stats["nonconstant"]
    print("schedules", dict(stats))



if __name__ == "__main__":
    boundaries()
    signatures()
    rectangle_counts()
    descriptors()
    differences()
    physical()
    overlaps()
    schedule_checks()
