"""Single-field false-hit bound for the adjusted 62-row walk."""

from collections import Counter, defaultdict
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_radial_common_budget import WIDTH
from grid_radial_common_density import BATCHES, CAP, N, SCALE, divisor_histogram
from grid_radial_order_tree import BITS, HEIGHT, LEAVES
from grid_radial_theta import END, PERIOD, adjust
from grid_strip_holdout import small_primes


TWO = arb(2)
LOG2 = TWO.log()
R = 1 << (BITS-1)
Y_BITS = HEIGHT//2
WRAP = 1024
L_BITS = N-BITS*LEAVES+6-2-PERIOD.bit_length()-WRAP


def chi(n):
    assert n % 2
    return 1 if n % 8 in (1, 7) else -1


def sieve_ratio():
    ratio = arb(1)
    for p in small_primes(END):
        ratio *= arb(p)/(p-1)
    assert END == 2**18 and PERIOD.bit_length() == 377_192
    assert arb("22.22433") < ratio < arb("22.22434")
    assert L_BITS == 220_865_734 and 2*Y_BITS == HEIGHT
    assert 2*BITS*LEAVES+94_027 < N
    # exp(y) <= 1+2y for 0 <= y <= 1/2.
    assert 2*arb(LEAVES)/(R-1) < TWO**-492
    return ratio


def small_primes_once():
    # p = 2jr + sign. For p <= 512r, checking all j <= 256 suffices.
    start = []
    for r in (1, 3):
        start.append(sum(arb(1)/(2*j) for j in range(1, 257)
                         for sign in (-1, 1) if chi(2*j*r+sign) == -sign))
    tail = 2*(arb(1)/((Y_BITS-BITS-3)*LOG2) + (arb(Y_BITS)/6).log())
    total = max(start) + tail
    assert total < arb("37.73")
    print("Small p coefficients for r mod 4 and tail", start, tail, "total", total)
    return total


def large_primes_once(ratio):
    # The denominator in the prime-counting estimate is > C-log(j).
    c = (L_BITS-BITS-3)*LOG2
    log_period = (PERIOD.bit_length()+2)*LOG2
    log_y = Y_BITS*LOG2
    assert c-log_y > 1
    first = (1+log_period)/(c-log_period)
    full = (1/(c-log_period) + (c/(c-log_y)).log())/ratio
    total = 2*ratio*(1+TWO**-492)*(first+full)
    assert total < arb("2.87")
    print("Large p coefficient", total)
    return total


def higher_powers():
    factor = 1 + arb(1)/END
    flexible = arb(0)
    split = arb(0)
    for e in range(2, 29):
        ell = e+1
        if not fmpz(ell).is_prime():
            split += 2*e*factor/END
            continue
        # The odd integers congruent to 0 or 1 modulo ell.
        odd = [j for j in range(1, 4*ell*ell, 2) if j % ell in (0, 1)]
        assert len(odd) >= 2*e
        flexible += factor*sum(arb(1)/j for j in odd[:2*e])
    tail = (2*TWO**BITS*arb(END)**-29
            * (29-28/arb(END))/(1-1/arb(END))**2)
    # All p >= r contribute <= sum_{e>=2} 4e/r**e, scaled by r-1.
    big = 16/arb(R)
    total = flexible + split + tail + big
    assert total < 12
    print("Higher powers, prime e+1, composite e+1, tail, total",
          flexible, split, tail, total)
    return total


def bounds():
    ratio = sieve_ratio()
    # One rounding cost 1/L per possible p per e, or per complementary d.
    rounding = (HEIGHT+2)*TWO**(Y_BITS+BITS-L_BITS)
    assert rounding < TWO**-1000
    scaled = small_primes_once() + large_primes_once(ratio) + higher_powers() + rounding
    assert scaled < 53
    print("Combined coefficient multiplying 1/(r-1)", scaled)
    bins, count, _ = divisor_histogram(CAP, 1)
    single = arb(sum(map(sum, bins)))/SCALE
    assert count == WIDTH and BATCHES*WIDTH == 57_074_844
    assert single < arb("3587255.404")
    error = TWO**(PERIOD.bit_length()-(N-BITS*LEAVES+6))
    expected = BATCHES*single/ratio*(1+error)
    assert expected < 10_007_494
    print("Sieve ratio, scale sum and expected survivors upper", ratio, single, expected)
    bad = BATCHES*TWO**-WRAP
    assert bad < TWO**-1018
    for population, bits in ((WIDTH*BATCHES, 479), (11_220_215, 481), (expected, 482)):
        bound = bad + 53*arb(population)/R
        assert bound < TWO**-bits
        print("Population, log2 risk upper", population, bound.log()/LOG2)


def toy_walk():
    """Partition a short shared walk, keeping all its rows' sieve data fixed."""
    q, d, period, m = 13, 3, 15, 806
    offsets = (0, 29, 523)
    rows = ((0, 2, 0), (1, 6, 1), (2, 18, 2))
    assert all(gcd(1+2*q*u, period) == 1 for _, u, _ in rows)
    records = defaultdict(list)
    for start in range(m):
        wraps = tuple(start+s >= m for s in offsets)
        records[wraps, start % (4*period//d)].append(start)
    total = 0
    for starts in records.values():
        for s, (residue, u, z) in zip(offsets, rows):
            for a in (1, 2, 3, 4, 5, 6, 10, 15):
                labels = []
                for start in starts:
                    k = 101 + residue + d*((start+s) % m)
                    n = 1 + 2*q*adjust(k, a, u, z, period, period)
                    assert n % 8 == 5 and n % q == 1
                    assert gcd(n, period) == gcd(1+2*q*a*k, period)
                    labels.append(n)
                step = 8*q*a*period
                assert all(y-x == step for x, y in zip(labels, labels[1:]))
                if gcd(labels[0], period) == 1:
                    assert gcd(labels[0], step) == 1
                total += len(labels)
    print("Toy wrap records and addresses", len(records), total)


def toy_hits():
    counts = Counter()
    limit = 300_000
    for r in (7, 13, 17, 31, 61, 97):
        first = next(i for i in range(5, 8*r+5, 8) if i % r == 1)
        for n in range(first, limit, 8*r):
            if gcd(n, 15) != 1:
                continue
            direct = sum(chi(d)*d + chi(n//d)*(n//d)
                         for d in range(1, isqrt(n)+1, 2) if n % d == 0)
            product = 1
            branches = []
            for p, e in fmpz(n).factor():
                p = int(p)
                w = chi(p)*p
                part = (w**(e+1)-1)//(w-1)
                product *= part
                if part % r or p == n:
                    continue
                if e == 1:
                    sign = -chi(p)
                    assert p % r == sign % r
                    other = n//p
                    assert other % r == sign % r and chi(other) == sign
                    branches.append("small" if p <= isqrt(limit) else "large")
                else:
                    assert abs(part)*(p-1) <= p**(e+1)
                    if fmpz(e+1).is_prime() and r > e+1:
                        assert (r-1) % (e+1) == 0
                        assert (part//r) % (e+1) in (0, 1)
                    branches.append("power")
            prime = bool(fmpz(n).is_prime())
            assert direct == product and (direct % r == 0) == (prime or bool(branches))
            counts["survivors"] += 1
            counts["primes"] += prime
            counts["false hits"] += bool(branches)
            counts.update(branches)
    assert all(counts[name] for name in ("small", "large", "power"))
    print("Toy Euler and divisor checks", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    bounds()
    toy_walk()
    toy_hits()
    print("CPU seconds", process_time()-start)
