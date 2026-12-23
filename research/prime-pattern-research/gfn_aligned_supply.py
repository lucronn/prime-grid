"""Count signed-transform field factors in a 2^21-exponent GFN radix."""

from bisect import bisect_left
from itertools import combinations
from math import ceil, comb, expm1, isqrt, log, log1p, log2, prod


N = 1 << 21
LOW = (256*3256033567)**4
HIGH = (256*3536515888)**4
GUARD = 10953
TARGET = GUARD*LOW**2


def fields():
    """Enumerate the full signed range, including composite k=585."""
    largest = ((1 << 33)-8)//(7*N)
    assert largest == 585
    primes = []
    for k in range(largest, 0, -1):
        q = k*N+1
        if all(q % d for d in range(3, isqrt(q)+1, 2)):
            primes.append(q)
    assert len(primes) == 68
    assert [p//N for p in primes[:11]] == [584, 581, 579, 578, 575, 554, 549, 543, 528, 521, 483]
    return primes


def products(pool, size, minimum, start=0, partial=1):
    """Prune decreasing positive factors using a repeated-largest-factor bound."""
    if size == 0:
        if partial >= minimum:
            yield partial
        return
    for i in range(start, len(pool)-size+1):
        if partial*pool[i]**size < minimum:
            break
        yield from products(pool, size-1, minimum, i+1, partial*pool[i])


def even_coprime_three(limit):
    return limit//2-limit//6


def five(primes):
    top = primes[:11]
    tail = [p for p in primes[11:] if prod(top[:10])*p >= TARGET]
    assert len(tail) == 29 and tail[-1] == 275*N+1
    assert HIGH//prod(tail[-5:]) == 8051 < tail[-1]
    viable = occupied = 0
    counts = []
    for k in range(6):
        # The completion is always six of the top eleven, even when k=5.
        outside = sorted(products(tail, k, -(-TARGET//prod(top[:11-k]))))
        total = 0
        for head in combinations(top, 5-k):
            completion = prod([q for q in top if q not in head][:6])
            first = prod(head)
            lower = -(-TARGET//(first*completion))
            for other in outside[bisect_left(outside, lower):]:
                s = first*other
                upper = min(HIGH//s, isqrt(completion//(GUARD*s)))
                assert GUARD*s*upper**2 <= completion
                assert upper == HIGH//s or GUARD*s*(upper+1)**2 > completion
                count = even_coprime_three(upper)-even_coprime_three((LOW-1)//s)
                assert count >= 0
                viable += 1
                occupied += count > 0
                total += count
        counts.append(total)
    assert (viable, occupied) == (94789, 92841)
    assert counts == [14151, 217037, 623179, 432840, 59152, 302]
    print("Five factors, possible subsets, viable, occupied", comb(40, 5), viable, occupied)
    print("By tail size and total", counts, sum(counts))
    return sum(counts)


def prime_count(x):
    """Count primes to x on the closed set of floor quotients of x."""
    r = isqrt(x)
    values = [x//i for i in range(1, r+1)]+list(range(x//r-1, 0, -1))
    counts = {v: v-1 for v in values}
    for p in range(2, r+1):
        if counts[p] == counts[p-1]:
            continue
        lower = counts[p-1]
        square = p*p
        for v in values:
            if v < square:
                break
            counts[v] -= counts[v//p]-lower
    return counts[x]


def prime_flags(limit):
    flags = bytearray([1])*(limit+1)
    flags[:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = bytes(limit//p-p+1)
    return flags


def four(primes):
    top = primes[:11]
    assert prod(top) >= GUARD*HIGH**2
    s = prod(top[:4])
    a, b = -(-LOW//s), HIGH//s
    all_u = even_coprime_three(b)-even_coprime_three(a-1)
    assert (a, b, all_u) == (219786157430, 305877334138, 28697058904)
    print("Top four, u bounds, even u avoiding three", a, b, all_u)
    p, q = -(-a//512), b//512
    assert 3 < p <= q < top[-1]
    fixed = prime_count(q)-prime_count(p-1)
    assert fixed == 8385890
    print("Shift nine, fixed S, prime interval and count", p, q, fixed)
    intervals = []
    for group in combinations(top, 4):
        divisor = prod(group) << 18
        intervals.append((-(-LOW//divisor), HIGH//divisor))
    low = min(a for a, _ in intervals)
    high = max(b for _, b in intervals)
    assert 3 < low < high < top[-1] and len(intervals) == 330
    flags = prime_flags(high)
    assert flags.count(1) == prime_count(high)
    assert flags.count(1, 0, low) == prime_count(low-1)
    sizes = [flags.count(1, a, b+1) for a, b in intervals]
    assert (min(sizes), max(sizes), sum(sizes)) == (23771, 36205, 9529920)
    print("Shift eighteen, d envelope, counts by S min/max, total",
          low, high, min(sizes), max(sizes), sum(sizes))
    return fixed, sum(sizes)


def study():
    primes = fields()
    print("Bit range", log2(LOW)*N, log2(HIGH)*N)
    print("Q/B² top eleven min/max", prod(primes[:11])/HIGH**2, prod(primes[:11])/LOW**2)
    qty = five(primes)
    fixed, variable = four(primes)
    for depth in (79, 83+log2(5/4), 84):
        prob = 1.781072417990198*depth/(log2(LOW)*N)
        needed = ceil(log(.5)/log1p(-prob))
        print("Conditional depth, optimistic p, tests at 50%, five-factor chance, required uplift",
              depth, prob, needed, -expm1(qty*log1p(-prob)), -expm1(log(.5)/qty)/prob)
        print("Minimum survivor fractions for four-factor prime pools", needed/fixed, needed/variable)
        if 83 < depth < 84:
            for shift in (9, 18):
                plain = shift*N-1
                mixed = 332192505-plain
                seconds = (plain*6.313053088+mixed*6.450033048)/1000
                print("Shift, primary days per job, primary years to threshold",
                      shift, seconds/86400, seconds*needed/(365*86400))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact inventory checks")
    study()
