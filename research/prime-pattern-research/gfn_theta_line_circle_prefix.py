"""Unequal even-path groups and a signed prefix at the first local digit."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import factorial, isqrt

from gfn_theta_line_circle_cofactor import N, Y, decimal, up
from gfn_theta_line_circle_euler_read import address, conditioned
from gfn_theta_line_circle_local import RISK, score, signed_product
from gfn_theta_line_circle_project import B
from gfn_theta_line_circle_weighted import mass
from gfn_theta_line_linear import FLOOR, rate
from structure import primes_through


TAGS = (0, 1, 2, 4)
BITS = (3, 1, 2, 3)


def tail_loss(low, high):
    """Lower sum of 1/p for p=1 mod 8 in (low,high]."""
    assert low >= isqrt(high) and low % 8 == high % 8 == 0
    flags = bytearray([1])*((high-low)//8)
    for p in primes_through(isqrt(high))[1:]:
        first = (-(low+1)*pow(8, -1, p)) % p
        flags[first::p] = bytes(len(range(first, len(flags), p)))
    scale = 10**14
    total = sum(scale//(low+1+8*k) for k, valid in enumerate(flags) if valid)
    return flags.count(1), F(total, scale)


def discount(power):
    """Log saving from the linear, quadratic or cubic minorant."""
    ratio = F(B, B+100)
    linear = (ratio-F(120, B+100))
    if power == 1:
        return linear/4
    if power == 2:
        return (7*linear/4-3*ratio**2/8)/4
    assert power == 3
    return (7*linear/4-21*ratio**2/64-ratio**3/32)/4


def discounted(ceiling, amount):
    return up(ceiling/sum(amount**k/factorial(k) for k in range(10)))


def bounds():
    for high in (1024, 65536):
        low = isqrt(high)
        primes = [p for p in primes_through(high) if low < p and p % 8 == 1]
        assert tail_loss(low, high) == (len(primes), F(sum(10**14//p for p in primes), 10**14))
    count, loss = tail_loss(2**16, Y)
    assert signed_product() <= 49
    cap = discounted(49, loss)
    print("Removed primes, lower harmonic mass, product cap", count, float(loss), float(cap))
    reduced = [discounted(cap, discount(d)) for d in (1, 2, 3)]
    print("Linear, quadratic and cubic caps", *(float(c) for c in reduced))
    assert discount(2) > F(".34374") and discount(3) > F(".34765")
    weights = (F(0), F(1), *(conditioned(k, cap, 16) for k in (2, 3, 4)))
    print("K2 through K4", *(float(k) for k in weights[2:]))
    return weights, reduced


def groups(depth, z, chunk=4):
    """Fit whole chunks into each block. Return the four-way class widths."""
    assert chunk % 4 == 0 and N % chunk == 0
    counts = [1 << j for j in range(depth-1, -1, -1)] + [1]
    numerators = [F(a)/(1+z*F(a, 1 << depth)) for a in counts]
    exact = [N//chunk*v/sum(numerators) for v in numerators]
    sizes = [int(x) for x in exact]
    order = sorted(range(len(exact)), key=lambda i: exact[i]-sizes[i], reverse=True)
    for i in order[:N//chunk-sum(sizes)]:
        sizes[i] += 1
    assert sum(sizes)*chunk == N and sizes[-1] > 0
    result = []
    for count, total in zip(counts, sizes):
        small, large = divmod(total, count)
        assert small > 0
        unit = chunk//4
        result.append([small*unit]*(count-large)+[(small+1)*unit]*large)
    return result


def threshold(i, j):
    weight = TAGS[j]
    if not weight:
        return 0
    shift = (weight & -weight).bit_length()-1
    return max(0, BITS[i]-shift)


def cross(weights):
    value = sum(weights[threshold(i, j)] for i, j in product(range(4), repeat=2) if i != j)
    assert value == 2*weights[3]+3*weights[2]+weights[1]
    return value


def debit(layout, weights, cap):
    terms = Counter(w for group in layout for w in group)
    fixed = cross(weights)
    cost = sum(count*(fixed*w*w+cap*4*w*(w-1)) for w, count in terms.items())
    return up(RISK*cost/N)


def alternatives(weights, cap):
    # Equal outer blocks. A final signed sum pays for any remaining pair.
    books = ((0, 1, 2), (0, 1, 2, 3), TAGS, tuple(range(5)),
             (*range(7), 8), tuple(range(9)))
    lengths = {}
    for tags in books:
        for a in tags:
            lengths[tags, a] = next(b for b in range(1, 5) if
                                    all((x-a) % (1 << b) and (x+a) % (1 << b)
                                        for x in tags if x != a))

    @cache
    def price(size, path, previous):
        if not path:
            return cap*size*(size-1)
        tags = path[0]
        classes = [len(range(i, size, len(tags))) for i in range(len(tags))]
        result = F(0)
        for i, j in product(range(len(tags)), repeat=2):
            a = tags[j]
            level = lengths[tags, tags[i]]-(a & -a).bit_length()+1 if a else 0
            k = max(previous, level)
            if i == j:
                result += price(classes[i], path[1:], k)
            else:
                result += classes[i]*classes[j]*weights[k]
        return result

    for depth, reads in ((13, 1), (12, 1), (11, 2)):
        width = N >> depth
        rows = [(up(RISK*price(width, path, 0)/width), path)
                for path in product(books, repeat=reads)]
        best, path = min(rows)
        print("Equal layout, parity, cases, best book, loss and .99",
              depth, len(rows), path, float(best), round(score(best), 10))
        if depth == 12:
            assert best == debit(groups(12, 0), weights, cap)


def floor_at(error, concentration, rho):
    mean = N*rate(25, rho)
    return (score(error, rho)+(-mean+D(".17")*mean**2).exp()
            -(-mean+decimal(concentration)*mean**2/2).exp())


def visits(layout):
    """Maximum parity ranks visited until the address is requested."""
    earlier = peak = 0
    for group in layout[:-1]:
        total = sum(group)*4
        earlier += total
        # Widths are nondecreasing, so the right path has maximal left-half cost.
        peak = max(peak, earlier+total-4*group[-1])
    return max(peak, earlier)


def prices(weights, caps):
    for depth in (11, 12):
        for z in (0, 1, 2, F(5, 2), 3, 4):
            layout = groups(depth, z)
            c = sum(F(4*sum(g), N)**2 for g in layout)+F(".005")
            assert c < F(".34")
            widths = [w for g in layout for w in g]
            error = debit(layout, weights, caps[1])
            floors = [floor_at(error, c, rho) for rho in (D(1), D(".99"))]
            old = score(error)
            print("Depth, z, classes, c, loss, nominal, .99, old .34", depth, z,
                  (min(widths), max(widths)), round(float(c), 9), float(error),
                  *(round(f, 10) for f in (*floors, old)))
            if depth == 11 or z == 0:
                assert floors[1] < FLOOR
            if depth == 12 and z == F(5, 2):
                print("Group slots", [sum(g)*4 for g in layout])
                print("Worst parity visits", visits(layout))
                print("Three bounds at .99", *(round(floor_at(debit(layout, weights, a), c,
                                                              D(".99")), 10) for a in caps))
                assert min(floors) > FLOOR > old


def ratios():
    # Integer prime degrees. Pick a shift covering the left limits of the log masses.
    primes = (5, 7, 11, 13, 17, 19, 23)
    limit = 17
    checked = 0
    for mask in product((False, True), repeat=len(primes)):
        support = [p for p, keep in zip(primes, mask) if keep]
        masses = mass(support, limit)
        cumulative = [sum(masses[:i+1]) for i in range(limit+1)]
        logs = [F(0)]*(limit+1)
        for p in support:
            degree = p.bit_length()-1
            for a in range(1, limit//degree+1):
                logs[a*degree] += F(degree, p**a)
        shift = max(F(3*i, 4)-sum(logs[:i]) for i in range(1, limit+1))
        area = sum(cumulative[:-1])
        for i in range(limit+1):
            value = sum(cumulative[:i])
            assert i*cumulative[i] == value+sum(logs[j]*cumulative[i-j] for j in range(1, i+1))
            assert value**4*(limit+shift)**7 <= area**4*(i+shift)**7
            checked += 1
    print("Area and log derivative checks", checked)


def permuted(weights, cap):
    for chunk in (4, 64, 128, 256, 512, 1024):
        population = N//chunk
        layout = groups(12, F(5, 2), chunk)
        assert all(4*w % chunk == 0 for g in layout for w in g)
        concentration = sum(F(4*sum(g), N)**2 for g in layout)
        pairs = debit(layout, weights, cap)
        draw = F(1, 2**128)
        collision = F("1.2")**2/(2*population)
        floors = [floor_at(pairs+draw+collision, concentration, rho) for rho in (D(1), D(".99"))]
        print("Chunk, c, pairs, nominal, .99", chunk, round(float(concentration), 9),
              float(pairs), *(round(f, 10) for f in floors))
        if chunk == 512:
            print("512 chunks per group", [sum(g)*4//chunk for g in layout])
            print("512 visits and class widths", visits(layout), sorted(set(w for g in layout for w in g)))
            assert min(floors) > FLOOR


def randomized_checks():
    # Six two-slot chunks, grouped 3+2+1. A duplicated prime chunk is already charged.
    labels = (0, 0, 0, 1, 1, 2)
    ordered = list(permutations(labels))
    pair_checks = split_checks = 0
    for a, b in combinations(range(12), 2):
        count = sum(row[a//2] != row[b//2] for row in ordered)
        assert count == (0 if a//2 == b//2 else 528)
        pair_checks += 1
    for k in range(7):
        good = sum(any(row[:k].count(i) % 2 for i in range(3)) for row in ordered)
        replacement = sum(any(row.count(i) % 2 for i in range(3)) for row in product(labels, repeat=k))
        assert F(good, len(ordered)) >= F(replacement, 6**k)-F(k*(k-1), 12)
        split_checks += 1
    fourier = 0
    for rates in product((0, 1, 3, 5, 6, 8, 10), repeat=3):
        if sum(rates) > 12:
            continue
        even = D(0)
        for signs in product((-1, 1), repeat=3):
            a = 1-sum(D(signs[i])/6 for i in labels)
            term = D(1)
            for r in rates:
                term *= 1-a*r/10
            assert term <= (-a*sum(rates)/10).exp()+D("1e-40")
            even += term/8
            fourier += 1
        direct = D(0)
        for enabled in product((0, 1), repeat=3):
            weight = D(1)
            for bit, r in zip(enabled, rates):
                weight *= D(r if bit else 10-r)/10
            k = sum(enabled)
            count = sum(all(row.count(i) % 2 == 0 for i in range(3))
                        for row in product(labels, repeat=k))
            direct += weight*count/6**k
        assert abs(even-direct) < D("1e-40")
    print("Chunk pairs, parity comparisons, Fourier terms", pair_checks, split_checks, fourier)


def first(word):
    if word % 2:
        return 1
    if word % 4:
        return 2
    return 3 if word % 8 else 0


def fixed_layout(weights, cap):
    # Read the ternary class, then its four-way child, then a signed offset.
    three = (1536, 1024, 1536)
    ternary = (0, 1, 2)
    small_bits = (2, 1, 2)
    for tags, bits in ((ternary, small_bits), (TAGS, BITS)):
        for i, a in enumerate(tags):
            assert 2*a % (1 << bits[i]) == 0
            for j, b in enumerate(tags):
                if i != j:
                    assert b % (1 << bits[i]) or a % (1 << bits[j])
                for sign in (-1, 1):
                    for noise in (0, 2, -2, 4, -4, 8):
                        if b*noise % (1 << bits[i]):
                            continue
                        word = sign*a+b*noise
                        result = min(word % 4, -word % 4) if tags == ternary else first(word)
                        assert result == i
    first_price = 2*three[0]*three[1]*weights[2]+three[0]**2*weights[1]
    for portions in ((16, 16, 16, 16), (17, 12, 18, 17)):
        error = old = first_price
        leaves = []
        for i, width in enumerate(three):
            sizes = [width*v//64 for v in portions]
            assert sum(sizes) == width
            leaves.extend(sizes)
            for j, k in product(range(4), repeat=2):
                if j == k:
                    error += sizes[j]*(sizes[j]-1)*cap
                    old += sizes[j]*(sizes[j]-1)*cap
                else:
                    t = threshold(j, k)
                    error += sizes[j]*sizes[k]*weights[t]
                    old += sizes[j]*sizes[k]*weights[max(t, int(i != 0))]
        loss = up(RISK*error/4096)
        legacy = up(RISK*old/4096)
        assert sum(leaves) == 4096 and max(leaves) <= 512
        offset = 0
        for leaf, width in enumerate(leaves):
            high, low = divmod(leaf, 4)
            for sign in (-1, 1):
                # A signed singleton in the leaf, with every possible address.
                top = min(sign*high % 4, -sign*high % 4)
                child = first(sign*TAGS[low])
                start = sum(leaves[:4*top+child])
                for j in range(width):
                    assert start+address(sign*j % 1024, 512, False) == offset+j
            offset += width
        floors = [score(loss, rho) for rho in (D(1), D(".99"))]
        print("Fixed leaf sizes, loss, nominal, .99, older .99", leaves, float(loss),
              *(round(f, 12) for f in (*floors, score(legacy))))
        assert min(floors) > FLOOR > score(legacy)


def controls():
    pairs = clean = bad = decoded = 0
    sample = (F(0), F(1), F(6), F(15))
    for width in range(1, 17):
        total = 0
        for i, j in product(range(4*width), repeat=2):
            if i == j:
                continue
            if i % 4 == j % 4:
                total += 31
            else:
                k = max((t for t in range(1, 4) if
                         TAGS[j % 4]*2**(t-1) % (1 << BITS[i % 4])), default=0)
                total += sample[k]
            pairs += 1
        assert total == cross(sample)*width**2+31*4*width*(width-1)
    for i, sign in product(range(4), (-1, 1)):
        for noise in product((0, -2, 2, -4, 4, 8), repeat=4):
            clean_word = all(v*tag % (1 << BITS[i]) == 0 for tag, v in zip(TAGS, noise))
            guess = first(sign*TAGS[i]+sum(tag*v for tag, v in zip(TAGS, noise)))
            if clean_word:
                assert guess == i
                clean += 1
            else:
                bad += guess != i
    for layout in (groups(12, F(5, 2)), groups(11, F(5, 2))):
        for w in set(w for g in layout for w in g):
            radix = 1 << (w-1).bit_length()
            for j in range(w):
                for sign in (-1, 1):
                    assert address((sign*j) % (2*radix), radix, False) == j
                    decoded += 1
    assert bad and clean
    print("Pairs, clear noise, outside errors, signed offsets", pairs, clean, bad, decoded)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 48
        weights, caps = bounds()
        alternatives(weights, caps[1])
        fixed_layout(weights, caps[1])
        prices(weights, caps)
        permuted(weights, caps[1])
        randomized_checks()
    ratios()
    controls()
