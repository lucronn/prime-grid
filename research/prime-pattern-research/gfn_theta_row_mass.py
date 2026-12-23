"""Independent 40-bit conditional row-mass bound with outward rational powers."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import permutations, product
from math import prod


N = 2766
ROWS = 2048
CUTOFF = 1 << 17
U = F(1, CUTOFF-2)
SQUARE = F(1, (1 << 23)*(CUTOFF-1))
EXECUTION = F(".0040042001")
SAMPLING = F(N*(N-1), 1 << 128)
TARGET = F(".500087571661")
RATE = F("1.781072417990197")*40/333192839
TOP = F("1.2")
SINGLE = F(ROWS, 2*N)
PAIR = F((ROWS-1)*(2*ROWS-1), 6*N*(N-1))


def lower_power(value):
    scale = 10**32
    word = value*scale//1
    for _ in range(11):
        word = word*word//scale
    return F(word, scale)


def price(count, density, c):
    mean = count*RATE*density
    assert 0 < mean <= TOP and 0 <= c < 1
    r = 1-2*(1-c)*mean/N
    miss = (1+r)*(1-lower_power(r))/(2*ROWS*(1-r))
    gate = 4*U/(1-U)*(PAIR*TOP**2+(SINGLE-PAIR)*c*TOP)
    return 1-miss-gate-EXECUTION-count*SQUARE-SAMPLING


def overflow(sizes, cap):
    omitted = [F(size-ROWS, size) for size in sizes]
    assert all(ROWS < size <= N for size in sizes)
    # Charge every prime in any overflow row first. Random omissions matter
    # only in the selected rows, before choosing which odd row to descend.
    return cap*len(sizes), F(ROWS, N)*cap*sum(omitted)


def controls():
    probs = [F(v, 16) for v in (1, 2, 12, 1, 3, 7, 0, 5)]
    row_means = [sum(probs[i:i+2]) for i in range(0, 8, 2)]
    row_signs = [prod(1-2*p for p in probs[i:i+2]) for i in range(0, 8, 2)]
    for u, sign in zip(row_means, row_signs):
        assert 1-abs(sign) >= 2*u*(1-u)
    # On the full support space the weight of a mask is product(bits)/16^8.
    numerators = [int(p*16) for p in probs]
    total = odd_last = cancellations = 0
    sizes = [0]*5
    for flags in product(range(2), repeat=3):
        sizes[2*flags[0]+flags[1]+flags[2]] += 1
    assert sizes == [1, 2, 2, 2, 1]
    for bits in product(range(2), repeat=8):
        weight = prod(a if bit else 16-a for a, bit in zip(numerators, bits))
        signs = [(-1)**sum(bits[i:i+2]) for i in range(0, 8, 2)]
        for a, b, c, d in permutations(signs):
            blocks = (a*b, c, d)
            miss = all(x == 1 for x in blocks)
            fourier = sum(prod(x for x, use in zip(blocks, flags) if use)
                          for flags in product(range(2), repeat=3))
            assert fourier == 8*int(miss)
            total += weight*int(miss)
            odd_last += int(a*b == c == 1 and d == -1)
            cancellations += int(miss and sum(bits) == 2 and signs == [1]*4)
    assert odd_last and cancellations
    exact = F(total, 24*16**8)
    direct = sum((1+a*b)*(1+c)*(1+d) for a, b, c, d in permutations(row_signs))/(8*24)
    assert exact == direct
    r = 1-sum(2*u*(1-u) for u in row_means)/4
    assert exact <= (1+r)*(1-r**4)/(8*(1-r))
    assert overflow([2049], F(".002"))[1] == F(2048, 2766*2049*500)
    print("Small miss, implicit successes, cancellations", exact, odd_last, cancellations)


def down(value):
    return f"{int(value*10**12//1)/10**12:.12f}"


def run(count, sizes):
    print("Survivors, overflow rows", count, len(sizes))
    for density in (F(1), F(".99")):
        for cap in map(F, (".002", ".01", ".025", ".035", ".04")):
            floor = price(count, density, cap)
            full, random = overflow(sizes, cap)
            print("Density, cap, net, discard, random", density, cap, down(floor),
                  down(floor-full), down(floor-random))
        lo, hi = 0, 100000
        while hi-lo > 1:
            mid = (lo+hi)//2
            cap = F(mid, 10**6)
            if price(count, density, cap)-overflow(sizes, cap)[1] > TARGET:
                lo = mid
            else:
                hi = mid
        print("Passing, failing cap (millionths)", lo, hi)
        assert price(count, density, F(lo, 10**6))-overflow(sizes, F(lo, 10**6))[1] > TARGET
        assert price(count, density, F(hi, 10**6))-overflow(sizes, F(hi, 10**6))[1] <= TARGET


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the small controls")
    parser = ArgumentParser()
    parser.add_argument("count", type=int)
    parser.add_argument("overflow_rows", type=int, nargs="*")
    args = parser.parse_args()
    controls()
    run(args.count, args.overflow_rows)
