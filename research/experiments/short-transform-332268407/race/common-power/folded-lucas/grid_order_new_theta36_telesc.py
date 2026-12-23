"""Translation tests for nonlinear postprocessing of cumulative eta coefficients."""
from collections import Counter, defaultdict
from math import prod
from time import process_time

from flint import arb, ctx, nmod_poly

from grid_affine_depth import FACTORS, LEAVES, N, TWO, W
from grid_order_new_theta36_line import K_BITS, coefficients, raw_rates
from grid_order_new_theta36_residue import LENGTH, make_code


WIDTH = 1 << 24


def change_rates():
    low, high, _, false, _ = raw_rates()
    assert WIDTH < LENGTH < prod((23, 29, 31, 37, 41))
    worst = prod(arb(p)/(p-1) for p in (23, 29, 31, 37))
    assert worst < arb("1.15")
    factor = worst*high**2*(1+TWO**-18)
    ordinary = high+false
    # An arbitrary degree shift may put all labels into a nonreduced class.
    # Separate the fixed odd common divisors and restore all allowed squares.
    half_bits = (N+2048)//2
    assert 55_000_000+half_bits+3-K_BITS < -1000
    assert (LEAVES+len(FACTORS)+1)*TWO**(half_bits-K_BITS) < TWO**-1000
    density = arb(W)/prod(p-1 for p in FACTORS)
    squares = arb.pi()**2/6*prod(1-arb(1)/p**2 for p in FACTORS)
    assert 2_000-K_BITS < -2000
    general = 2*density*(1+TWO**-492)*(1+TWO**-2000)*squares
    general /= (K_BITS-2000)*TWO.log()
    general += 4*TWO**-1000
    print("Gap factor, translated raw mark rates ordinary, general",
          worst.str(12), ordinary.str(13), general.str(13))

    def odd(length, mean, second):
        exceptional = arb("2.003")*length*mean/668
        return mean*(low-false)-factor*(second+exceptional)

    return odd, ordinary, general


def masks(odd, ordinary, general):
    mean = arb(WIDTH+1)/2
    second = arb(WIDTH+1)*(2*WIDTH+1)/6+arb(1)/2
    one = odd(WIDTH, mean, second)
    assert one > arb("0.14091") and mean*ordinary < arb("0.216")
    print("Single-line change lower, upper", one.str(14), (mean*ordinary).str(14))
    for lines, percent, a, b in ((6, 99, 16_034_636, 5_339_570), (7, 95, 13_670_118, 4_552_180),
                                 (6, 90, 9_019_061, 3_003_368), (8, 85, 6_416_180, 2_136_602),
                                 (8, 80, 2_518_638, 838_712)):
        pooled = (1-(1-2*one)**lines)/2
        residual = pooled-lines*TWO**-18/WIDTH-TWO**-1000-2*arb(100-percent)/100
        assert residual > a*ordinary and residual > b*general
        print("Lines, target %, change lower, necessary terms above ordinary and general",
              lines, percent, pooled.str(12), (residual/ordinary).str(13), (residual/general).str(13))


def residues(odd, ordinary, general):
    floors = {2: (4_025_815, 1_340_605), 4: (3_197_038, 1_064_620),
              8: (1_865_292, 621_146), 16: (970_079, 323_038), 32: (465_138, 154_892)}
    for limit, a, b in ((23, 1_940_000, 646_000), (32, 1_410_000, 470_000)):
        blocks = make_code(limit)[0].blocks
        denominator = sum(d*w for d, w in blocks)
        costs = []
        for d, w in blocks:
            m = 1+(LENGTH-2)//d
            assert (m-1)*d+1 < LENGTH
            change = odd(LENGTH, 2*m, (2*m)**2)/2
            drift = (arb(m*d)/2+1)*TWO**-18/LENGTH
            available = change-drift-TWO**-1000
            costs.append((available, d*w))
            if limit == 32 and d in floors:
                margin = available-arb("0.002")
                assert margin > floors[d][0]*ordinary and margin > floors[d][1]*general
                print("d, change minus drift, minimum terms at 0.1% ordinary, general",
                      d, available.str(11), (margin/ordinary).str(12), (margin/general).str(12))
        for taps, rate in ((a, ordinary), (b, general)):
            lower = sum(w*max(arb(0), h-taps*rate) for h, w in costs)/(2*denominator)
            assert lower > arb("0.001")
            print("Cutoff, terms ceiling, weighted error lower", limit, taps, lower.str(12))


def carry_masks():
    for bits in range(1, 10):
        size = 1 << bits
        internal = Counter()
        changes = []
        for mask in range(size):
            flag = [(mask & i).bit_count() % 2 for i in range(size)]
            num = sum(x != y for x, y in zip(flag, flag[1:]))
            internal[num] += 1
            for c in (0, 1):
                changes.append(num+c+(c ^ flag[-1]))
        assert internal == Counter(range(size))
        assert sum(changes) == size*(size+1)
        assert 6*sum(h*h for h in changes) == len(changes)*((size+1)*(2*size+1)+3)
    print("Affine masks checked", sum(2 << bits for bits in range(1, 10)))


def finite():
    length = 1 << 16
    binary, marked = coefficients(length)
    q, width = 127, 8
    x = 1 << 18
    k = (x+24*q-1)//(24*q)
    base = (q-1)//2
    masks = [(u, c, [(u & i).bit_count() % 2 ^ c for i in range(width)])
             for u in range(width) for c in (0, 1)]
    signatures = defaultdict(Counter)
    totals = Counter()

    def at(a):
        index = base+q*a
        assert 0 <= index < length
        return index

    for b in range(1, 9):
        prefixes = {}
        for d in (1, 2, 3, 4, 5, 7, 8):
            poly = nmod_poly([1]+[0]*(d*q*b-1)+[1], 2)
            prefixes[d] = binary.mul_low(poly.inverse_series_trunc(length), length)

        def features(a):
            return (int(prefixes[1][at(a)]), int(prefixes[2][at(2*a)]),
                    int(prefixes[1][at(3*k-a)]))

        for a in range(k, 2*k):
            current, shifted = features(a), features(a+b)
            event = (marked[at(a+b)], marked[at(2*(a+b))], marked[at(3*k-a)])
            assert tuple(i ^ j for i, j in zip(current, shifted, strict=True)) == event
            totals["prefix changes checked"] += 3
            row = [marked[at(a+i*b)] for i in range(width+1)]
            for u, c, flags in masks:
                y = sum(bit*flag for bit, flag in zip(row[:-1], flags, strict=True)) % 2
                next_y = sum(bit*flag for bit, flag in zip(row[1:], flags, strict=True)) % 2
                transitions = [i for i in range(width+1) if
                               (i > 0 and flags[i-1]) != (i < width and flags[i])]
                assert y ^ next_y == sum(row[i] for i in transitions) % 2
                signatures[b, a % b, u, c, current][y] += 1
                totals["mask changes checked"] += 1
                totals["changed masks"] += y != next_y
                totals["forced error pairs"] += y != next_y and current == shifted and a+b < 2*k
            for d in prefixes:
                if d == 1:
                    continue
                m = 1+(width-2)//d

                # The periodic flip can be different for adjacent addresses.
                def prefix(offset):
                    value = a+offset*b
                    return int(prefixes[d][at(value)]) ^ ((value//b) % d == 0)

                first = prefix(-d) ^ prefix(1-d)
                second = prefix((m-1)*d) ^ prefix((m-1)*d+1)
                assert first ^ second == sum(row[d*j] ^ row[d*j+1] for j in range(m)) % 2
                totals["double differences"] += 1
    errors = sum(min(words[0], words[1]) for words in signatures.values())
    assert 2*errors >= totals["forced error pairs"] > 0
    assert errors == 2982 and totals["mask changes checked"] == 11136
    assert totals["changed masks"] == 5056 and totals["double differences"] == 4176
    print("Reduced test totals", dict(totals), "best unrestricted lookup errors", errors)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    started = process_time()
    bounds = change_rates()
    masks(*bounds)
    residues(*bounds)
    carry_masks()
    finite()
    print("CPU seconds", round(process_time()-started, 3))
