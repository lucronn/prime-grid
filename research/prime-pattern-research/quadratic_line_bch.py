"""Low-degree binary draws, exact moment controls and parity search prices."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import ceil, comb, factorial, prod
from random import Random
from time import process_time

from cycle_bit import SQUARE_SECONDS
from quadratic_line_cubes import BAND, INDEX_BITS, U, W
from quadratic_line_fourth import balanced, capacities
from quadratic_line_start import K_BITS
from smooth import row_rank
from theta_decode import Field


RISK = Q(".000387")
LOW = BAND[0]


def tag(field, v, order):
    result = 1
    for j in range(1, order, 2):
        result |= field.power(v, j) << (1+field.degree*(j//2))
    return result


def linear(columns, mask):
    value = 0
    while mask:
        bit = mask & -mask
        value ^= columns[bit.bit_length()-1]
        mask -= bit
    return value


def poly(field, coeffs, v):
    result = 0
    for c in reversed(coeffs):
        result = field.mul(result, v) ^ c
    return result


def basis(field, coeffs):
    """Collect the 2-power iterates of each odd-degree monomial."""
    columns = [coeffs[0]]
    for odd in range(1, len(coeffs), 2):
        for i in range(field.degree):
            value, term, degree = 0, 1 << i, odd
            while degree < len(coeffs):
                value ^= field.mul(coeffs[degree], term)
                degree *= 2
                term = field.mul(term, term)
            columns.append(value)
    return columns


def affine_batches(evaluate, degree, low_bits, count):
    """Evaluate a Boolean quadratic using a fixed low table and Gray updates."""
    unit = [1 << j for j in range(degree)]
    zero = evaluate(0)
    single = [evaluate(x) ^ zero for x in unit]
    pair = {(i, j): evaluate(unit[i] ^ unit[j]) ^ single[i] ^ single[j] ^ zero
            for i, j in combinations(range(degree), 2)}

    def quadratic(indices):
        result = 0
        for i in indices:
            result ^= single[i]
        for i, j in combinations(indices, 2):
            result ^= pair[i, j]
        return result

    width = 1 << low_bits
    table = [zero ^ quadratic([i for i in range(low_bits) if v >> i & 1])
             for v in range(width)]
    for start in range(0, count, width):
        high = [j for j in range(low_bits, degree) if start >> j & 1]
        offset = quadratic(high)
        derivatives = [0]*low_bits
        for i in range(low_bits):
            for j in high:
                derivatives[i] ^= pair[i, j]
        for j in range(min(width, count-start)):
            if j:
                offset ^= derivatives[(j & -j).bit_length()-1]
            lo = j ^ (j >> 1)
            yield start+lo, table[lo] ^ offset


def field_controls():
    field = Field(4)
    checks = Counter()
    rng = Random(20261218)
    for order in (4, 6):
        tags = [tag(field, v, order) for v in range(16)]
        for size in range(1, order+2):
            for subset in combinations(tags, size):
                assert row_rank(subset) == size
                checks["independent subsets"] += 1
        short = [tag(field, v, order-2) for v in range(16)]
        losses = sum(row_rank(a) < order for a in combinations(short, order))
        assert losses
        checks["lost subsets"] += losses
        # The first eight tags give the single relation XOR of all eight.
        assert row_rank(tags[:8]) == 7
        law = Counter(sum(((t & mask).bit_count() % 2) << i for i, t in enumerate(tags[:8]))
                      for mask in range(2**(1+2*order)))
        assert len(law) == 128 and len(set(law.values())) == 1
        assert all(word.bit_count() % 2 == 0 for word in law)
        checks["one-bit seeds"] += sum(law.values())
        for degree in (4, 8, 12, 22):
            f = Field(degree)
            coeffs = [rng.randrange(2**degree) for _ in range(order)]
            random_basis = [rng.randrange(2**degree) for _ in range(1+degree*(order//2))]
            for from_poly, columns in ((True, basis(f, coeffs)), (False, random_basis)):
                def evaluate(v):
                    return linear(columns, tag(f, v, order))

                for count in (min(2**degree, 4096), min(2**degree, 4096)-3):
                    seen = set()
                    for v, value in affine_batches(evaluate, degree, min(8, degree), count):
                        assert value == evaluate(v) and v not in seen
                        if from_poly:
                            assert value == poly(f, coeffs, v)
                        seen.add(v)
                        checks["quadratic evaluations"] += 1
                    assert len(seen) == count
    print("Seed checks", dict(checks))


def label_controls():
    # For eight tags with xor zero, count output tuples by xor and hit parity.
    results = []
    for selected in ({0, 1, 2, 3}, {0, 1, 2, 4}):
        law = Counter({(0, 0): 1})
        for _ in range(8):
            update = Counter()
            for (total, parity), count in law.items():
                for x in range(16):
                    update[total ^ x, parity ^ (x in selected)] += count
            law = update
        prob = Q(law[0, 1], 16**7)
        assert law[0, 0]+law[0, 1] == 16**7
        signs = [sum((-1)**((a & x).bit_count()+int(x in selected))
                     for x in range(16)) for a in range(16)]
        assert 1-2*prob == sum(Q(x, 16)**8 for x in signs)
        results.append(prob)
    iid = (1-Q(1, 2)**8)/2
    assert len(set(results+[iid])) == 3
    print("Equal-size label sets, iid, eight-slot odd probabilities", *results, iid)


def binomial(n, p, order):
    return sum(comb(n, j)*(-2*p)**j for j in range(order+1))


def exp_poly(x, order):
    return sum((-2*x)**j/factorial(j) for j in range(order+1))


def bernstein(coeffs):
    degree = len(coeffs)-1
    return [sum(coeffs[i]*Q(13, 20)**i*Q(comb(j, i), comb(degree, i)) for i in range(j+1))
            for j in range(degree+1)]


def relaxed_checks():
    for order in (4, 6, 14):
        c = [Q((-2)**j, 2*factorial(j)) for j in range(order+1)]
        c[0] = Q(1)
        if order < 14:
            c.extend([Q(), Q(2**(order+1), factorial(order+2))])
        derivative = [j*c[j] for j in range(1, len(c))]
        curvature = [Q()]*(2*len(c)-3)
        for i, a in enumerate(c):
            for j, b in enumerate(c):
                if i+j >= 2:
                    curvature[i+j-2] += a*b*(j*(j-1)-i*j)
        assert max(bernstein(derivative)) < 0 and min(bernstein(curvature)) > 0
    for n in range(65):
        for k in (4, 6):
            assert binomial(n, 1, k) >= (-1)**n
            for p in (Q(1, 2), Q(1, 10), Q(1, 37), LOW/W):
                assert (1-2*p)**n <= binomial(n, p, k) <= exp_poly(n*p, k)
    print("Relaxed Bernstein certificates, even truncations, Jensen checks", 3, 130, 520)


@cache
def miss(n, k, model, mean, width):
    p = mean/width
    if model == "binomial":
        return (1+binomial(n, p, k))/2
    x = n*p
    if model == "charged":
        return (1+exp_poly(x, k+2))/2+(2*x)**(k+1)/(2*factorial(k+1))
    if model == "iid":
        # Bound log(1-t) between -t-t²/(2(1-t)) and -t-t²/2.
        x += n*p*p/(1-2*p) if k == 13 else n*p*p
    return (1+exp_poly(x, k))/2


def chance(sizes, k, model="binomial", mean=LOW, width=W):
    return 1-prod(miss(n, k, model, mean, width) for n in sizes)-RISK*sum(sizes)/width


def threshold(blocks, k, model="binomial"):
    caps = capacities(23, blocks)
    left, right = 0, W
    assert chance(caps, k, model) >= Q(1, 2)
    while left+1 < right:
        mid = (left+right)//2
        if chance(balanced(caps, mid), k, model) >= Q(1, 2):
            right = mid
        else:
            left = mid
    sizes = balanced(caps, right)
    assert chance(balanced(caps, left), k, model) < Q(1, 2) <= chance(sizes, k, model)
    return right, sizes


def balance_tests():
    checks = 0
    for k in (4, 6):
        for depth in (3, 4):
            for blocks in range(2, depth+2):
                caps = capacities(depth, blocks)
                scores = {}
                for lengths in product(*(range(x+1) for x in caps)):
                    total = sum(lengths)
                    score = chance(lengths, k, width=2**depth)
                    scores[total] = max(scores.get(total, Q()), score)
                    checks += 1
                for total, score in scores.items():
                    assert chance(balanced(caps, total), k, width=2**depth) == score
    print("Small allocations", checks)


def worst_case():
    checks = 0
    for k in (4, 6):
        for n in range(1, 33):
            p = Q(13, 20*n)
            law = [comb(n, j)*p**j*sum(comb(n-j, i)*(-p)**i for i in range(k-j+1))
                   for j in range(min(n, k)+1)]
            assert min(law) >= 0 and sum(law) == 1
            for r in range(k+1):
                assert sum(prob*comb(j, r) for j, prob in enumerate(law)) == comb(n, r)*p**r
            assert sum(law[::2]) == (1+binomial(n, p, k))/2
            checks += 1
    print("Sharp moment distributions", checks)


def price(sizes):
    slots = sum(sizes)
    word = INDEX_BITS//8
    padded = ceil(INDEX_BITS/22)*22
    # All 254 quadratic terms, the low table and temporary storage.
    storage = (254+256+67+12)*word+6*ceil(padded/8)
    seed = len(sizes)*6*ceil(padded/8)
    paths = []
    for i, size in enumerate(sizes):
        count = sum(sizes[:i]) + (size if i+1 < len(sizes) else 0)
        while size > 1:
            size = (size+1)//2
            count += size
        paths.append(count)
    visits = max(paths)+1
    assert visits <= slots+23
    # Include both partial batches per interval, plus the selected point.
    blocks = ceil(visits/256)+48
    setup = len(sizes)*(67*8+254*72+256*39)
    traffic = (setup+226*blocks+5*visits+24*8)*word+seed
    print("Slots, path visits before final reconstruction", slots, paths)
    print("Seed, resident bytes, full index table bytes", seed, storage, slots*word)
    print("Modeled bytes, GB/s for 1 ms, peak seconds", traffic,
          traffic/(slots*1e6), traffic/320e9)
    for extra in (Q(), Q(1, 1000), SQUARE_SECONDS):
        path = (4*K_BITS-1)*SQUARE_SECONDS+(4*K_BITS-2*U+1)*extra
        spare = 290*86400-Q(slots, 1000)-2*path
        print("Path days, spare days/call, seconds per slot", float(path/86400),
              float(spare/(23*86400)), float(spare/slots))


def schedules():
    for scans in (2, 3, 4, 6, 12, 24):
        counts = [threshold(scans, k)[0] for k in (4, 6)]
        for model in ("poisson", "iid"):
            lo = threshold(scans, 13, model)[0]
            hi = threshold(scans, 14, model)[0]
            assert lo == hi
            counts.append(hi)
        print("Scans, k4, k6, Poisson, iid", scans, *counts)
    for k in (4, 6):
        print("Charged, relaxed, exact", k, threshold(6, k, "charged")[0],
              threshold(6, k, "poisson")[0], threshold(6, k)[0])
        for size in (6_140_432, 6_377_292):
            print("Reference floor", k, size, float(chance(balanced(capacities(23, 6), size), k)))
    _, sizes = threshold(6, 6)
    print("Six-scan lengths and floor", sizes, float(chance(sizes, 6)))
    price(sizes)
    rounded = balanced(capacities(23, 6), 6_000_000)
    print("Rounded lengths, floor", rounded, float(chance(rounded, 6)))
    price(rounded)


if __name__ == "__main__":
    start_time = process_time()
    field_controls()
    label_controls()
    relaxed_checks()
    worst_case()
    balance_tests()
    schedules()
    print("CPU beyond imports", process_time()-start_time)
