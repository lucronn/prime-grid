"""Cost of issuing later sieve work on contiguous and strided survivor sublists."""

from decimal import Decimal as D, getcontext
from math import ceil, gcd, isqrt, prod
from random import Random
from statistics import median
from time import process_time_ns


def intervals(live, gap):
    if not live:
        return
    start = last = live[0]
    for i in live[1:]:
        if i - last - 1 > gap:
            yield start, last
            start = i
        last = i
    yield start, last


def windows(mask, length, m):
    lead = length if not mask else (mask & -mask).bit_length() - 1
    tail = length - mask.bit_length()
    window = (1 << (m + 1)) - 1
    return min(m, lead) + min(m, tail) + sum(
        mask & (window << i) == 0 for i in range(length - m))


def optimum(length, price, strides):
    # Twice the cost, admitting any overlap. The first uncovered bit must be covered.
    options = {}
    for first in range(length):
        for step in range(1, length + 1 if strides else 2):
            word = 0
            for k, i in enumerate(range(first, length, step), 1):
                word |= 1 << i
                options[word] = 2 * k + price
    result = [0]
    for mask in range(1, 1 << length):
        pivot = mask & -mask
        result.append(min(fee + result[mask & ~piece] for piece, fee in options.items()
                          if piece & pivot))
    return result


def covers():
    cases = better = 0
    for length in range(1, 9):
        for price in range(2 * length + 1):
            contiguous = optimum(length, price, False)
            strided = optimum(length, price, True)
            for mask in range(1 << length):
                live = [i for i in range(length) if mask & (1 << i)]
                greedy = sum(price + 2 * (b - a + 1) for a, b in intervals(live, price // 2))
                saved = windows(mask, length, price // 2) + windows(mask, length, (price + 1) // 2)
                assert contiguous[mask] == greedy == 2 * length + price - saved
                assert 2 * len(live) + price * bool(live) <= strided[mask] <= greedy
                better += strided[mask] < greedy
                cases += 1
    assert better
    print("covers, strict stride gains", cases, better)


def sieve(end):
    table = bytearray([1]) * (end + 1)
    for p in range(2, isqrt(end) + 1):
        if table[p]:
            table[p*p::p] = bytes((end - p*p) // p + 1)
    return [p for p in range(2, end + 1) if table[p]]


def affine(first, step, length, primes):
    flags = bytearray([1]) * length
    for p in primes:
        if step % p == 0:
            if first % p == 0:
                return bytearray(length)
        else:
            i = (-first * pow(step, -1, p)) % p
            if i < length:
                flags[i] = 0
    return flags


def decode(flags):
    live = tuple(i for i, bit in enumerate(flags) if bit)
    return live, live[:1], sum(i + 1 for i in live) % (1 << 20)


def evaluate(method, inputs, cutoff):
    primes = [p for p in sieve(4093) if p > 31]
    if method == "whole":
        total = prod(primes)
    if method in ("split", "rolling", "gather", "restart"):
        small = [p for p in primes if p <= cutoff]
        large = prod(p for p in primes if p > cutoff)
        if method in ("split", "rolling"):
            early = prod(small)
    results = []
    for first, step, length in inputs:
        if method == "roots":
            flags = affine(first, step, length, primes)
        elif method == "whole":
            flags = [gcd(first + step * i, total) == 1 for i in range(length)]
        elif method == "split":
            labels = (first + step * i for i in range(length))
            flags = [gcd(label, early) == 1 and gcd(label, large) == 1 for label in labels]
        elif method == "rolling":
            flags = []
            label = first
            for _ in range(length):
                flags.append(gcd(label, early) == 1 and gcd(label, large) == 1)
                label += step
        else:
            flags = affine(first, step, length, small)
            live = [i for i, ok in enumerate(flags) if ok]
            if method == "gather":
                for i in live:
                    flags[i] = gcd(first + step * i, large) == 1
            else:
                for a, b in intervals(live, 1):
                    label = first + step * a
                    for i in range(a, b + 1):
                        flags[i] &= gcd(label, large) == 1
                        label += step
        results.append(decode(flags))
    return results


def miniatures(confirmation=False):
    wheel = prod(sieve(31))
    all_primes = [p for p in sieve(4093) if p > 31]
    methods = ("whole", "split", "roots", "gather", "restart")
    if confirmation:
        methods = ("rolling",) + methods[::-1]
    for bits, cutoff in ((20, 67), (1000, 127)):
        rng = Random(bits + int(confirmation))
        inputs = [(1 + wheel * (2**bits + rng.getrandbits(bits - 1)),
                   wheel * (1 + 2 * rng.getrandbits(bits - 8)), 24) for _ in range(16)]
        # Force all-struck and zero-step no-strike branches in the first band.
        common = 2**bits + (-pow(wheel, -1, 37) - 2**bits) % 37
        inputs.extend([(1 + wheel * common, wheel * 37, 24),
                       (1 + wheel * 37 * 2**bits, wheel * 37, 24)])
        reference = [decode([all((a + d * i) % p for p in all_primes) for i in range(l)])
                     for a, d, l in inputs]
        elapsed = {method: [] for method in methods}
        for j in range(len(methods)):
            for method in methods[j:] + methods[:j]:
                started = process_time_ns()
                answer = evaluate(method, inputs, cutoff)
                elapsed[method].append((process_time_ns() - started) / 1e6)
                assert answer == reference
        print("toy", bits, cutoff, confirmation, len(inputs) * 24, sum(len(ans[0]) for ans in reference))
        for method, times in elapsed.items():
            print(method, "min, median, max ms", *(round(x, 5) for x in
                                                  (min(times), median(times), max(times))))


PRIME_COUNTS = {25: 2063689, 26: 3957809, 27: 7603553, 28: 14630843, 32: 203280221}


def theta(h):
    def error(bits):
        return 1 / (2 * (bits * D(2).ln())**2)

    return (D(25) / h * (1 - error(25)) / (1 + error(h)),
            D(25) / h * (1 + error(25)) / (1 - error(h)))


def restart(length, dead, ratio):
    zero = length * dead
    one = (length - 1) * dead**2 + 2 * dead
    return (zero - ratio * length) / (zero - one + ratio)


def strided_bound(length, dead):
    choices = length**2 * (1 + D(length).ln())
    m = ceil((2 * choices).ln() / -dead.ln())
    assert choices * dead**m <= D(".5")
    expected = m + dead / (1 - dead) + (length + m) * D("2.60e-9")
    return m, expected / (length + m)


def calendar():
    getcontext().prec = 52
    n = 2**23
    year = 31557600
    primary, replay = D("2444166.9146681768"), D("2555077.8216681768")
    for g in (256, 192):
        l = n // g
        size = g * l
        room = year - 75 * 86400 - 9400 * g - n * D(".0010003") - 8 * (primary + 1) - replay
        tape = (173058804 + 173058884) * g // 8
        baseline = room / size
        assert (-2 * size * D(".0015")**2).exp() + D(2)**-100 < D(2)**-50
        print("panels, baseline, room", g, float(baseline), room)
        for h in range(26, 35):
            lower, upper = theta(h)
            dead = 1 - lower
            min_count = D(2)**h / (h * D(2).ln()) - PRIME_COUNTS[25]
            optimistic = min_count * (2 * g) * D(".000007865")
            gain_one = room * (((l - 1) * dead**2 + 2 * dead) / (l + 1) + D(2)**-100)
            assert gain_one < optimistic
            m, stride_fraction = strided_bound(l, dead)
            assert room * stride_fraction < optimistic
            if h == 34:
                assert optimistic > room
            if h not in PRIME_COUNTS:
                continue
            count = PRIME_COUNTS[h] - PRIME_COUNTS[25]
            batches = ceil(count / 65536)
            early = g + batches * (D("8.015529") + (2 * g + 1) * 65536 * D(".000009622")
                                   + D(tape) / 320000000000)
            cap = ceil(size * (upper + D(".0015")))
            saved = room - early - baseline * cap
            service = (room - early) / cap
            crossing = [restart(l, d, early / room) for d in (1 - upper, dead)]
            print("h, batches, early, cap, saved, service, year %, speed", h, batches,
                  float(early), cap, float(saved), float(service), float(100 * saved / year),
                  float(year / (year - saved)))
            print("theta, restart crossing, stride m, stride %, one gain, fast floor",
                  *map(float, (lower, upper, *crossing, m, 100 * stride_fraction,
                               gain_one, optimistic)))
            if (g, h) in ((256, 27), (192, 28)):
                setup = D(".25") if g == 256 else D(".50")
                c = room / (size + g * setup)
                benefit = c * (1 - setup) * (size - cap) - early
                print("fractional setup, cap saving, year %, speed", setup,
                      *map(float, (benefit, 100 * benefit / year, year / (year - benefit))))


if __name__ == "__main__":
    covers()
    miniatures()
    miniatures(confirmation=True)
    calendar()
