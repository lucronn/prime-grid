"""Bound all sharing through a common rational divisor on one screened scan."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, gcd
from time import process_time

from flint import arb, ctx, fmpz

from quadratic_line_deep import CLASSES, MASS, strike_loss
from quadratic_line_masks import budget, lines
from quadratic_line_rank import ball
from quadratic_line_start import K_BITS
from quadratic_line_stride import sample
from quadratic_line_supply import errors
from quadratic_line_visible import partial, prefix
from quadratic_line_window import RAW, WINDOW

Y = 2**36
TOP = 2**43


def density():
    density, lo, hi, classes = prefix()
    x = MASS-lo
    eta = Q(1, 16384)
    profiles = ((False, (13, 12, 9, 6, 5, 2)), (True, (14, 13, 10, 7, 4)),
                (True, (16, 13, 10, 9, 6)))
    for upper, profile in profiles:
        direction = 1 if upper else -1
        wrong = 0
        for a, b in product(range(33), repeat=2):
            terms = [(-1)**j*comb(b, j)*partial(a, d) for j, d in enumerate(profile)]
            exact = int(a+b == 0)
            assert direction*(sum(terms)-exact) >= 0
            wrong += direction*(sum(terms[:-1])-exact) < 0
        assert wrong
        lost = sum(x**j*hi**(d+1)/(factorial(j)*factorial(d+1))
                   for j, d in enumerate(profile))
        endpoint = sum(comb(CLASSES, j)*errors(classes, d) for j, d in enumerate(profile))
        print("Profile, pointwise checks, missing-term failures, endpoint bits",
              profile, 33**2, wrong, endpoint.bit_length())
        if not upper:
            series = sum((-1)**j*x**j/factorial(j) for j in range(len(profile)))
            repeats = sum(comb(j, 2)*eta*x**(j-1)/factorial(j) for j in (2, 4))
            main = density*(series-repeats)-lost
            low = main-Q(endpoint, RAW//2**58)
            print("Lower through 58 bits", float(low))
        else:
            assert density < Q(".206")
            main = Q(".09267034")+lost+Q(".206")*x**5/factorial(5)
            if profile[0] == 14:
                high = main+Q(endpoint, RAW//2**64)
                print("Upper through 58 and 64 bits", float(main+Q(endpoint, RAW//2**58)), float(high))
            else:
                tight = main+Q(endpoint, RAW//2**45)
                print("Upper through 45 bits", float(tight))
    assert 0 < low < high < 1
    return low, high, tight


def prime_mass():
    """Bound the sum of reciprocal squares, charging endpoint logarithms."""
    lower, upper = arb(0), arb(0)
    for exponent in range(36, 43):
        x, y = arb(2)**exponent, arb(2)**(exponent+1)
        base = (1/x-1/y)/4
        first, last = 1/(x*x.sqrt()), 1/(y*y.sqrt())
        error = arb("4.144")*(first+last+4*(first-last)/3)
        lower += (base-error)/y.log()
        upper += (base+error)/x.log()
    # Every excluded prime here is larger than Y and divides AD.
    exceptions = (4*K_BITS+4)//36
    lower -= arb(exceptions)/Y**2
    tail = 1/(arb(TOP)*(arb(TOP)/16).log())
    print("Lower mass, upper mass, BT tail, exceptional count",
          float(lower), float(upper), float(tail), exceptions)
    first, last = arb(Y).log(), arb(TOP).log()
    best = ((1-1/first+2/first**2)/(Y*first)-(1-1/last)/(TOP*last))/4
    best += arb("4.144")*7/(3*Y*arb(Y).sqrt()*first)
    assert lower < best < upper
    print("Integrated upper", float(best))
    return lower, upper+tail, best, tail


def composite_gcd(mass):
    distinct = 256*WINDOW**2*mass**2
    repeated = 32*WINDOW**2*mass/Y**2
    factors = (4*K_BITS+2)//36
    huge = Q(15*WINDOW**2*comb(factors+1, 2), 2*RAW)
    total = distinct+repeated+ball(huge)
    assert total < arb("2.5e-8")
    print("Composite gcd risk, mixed, squares, above period, total",
          float(distinct), float(repeated), float(huge), float(total))


def large_tail(limit):
    # One incidence at every pair of distinct root positions. For p>R, use degree four.
    huge = Q(3*WINDOW**2*((4*K_BITS+2)//252), 2*RAW)
    all_integers = Q(32*WINDOW**2, limit)+huge
    # For each split class use the integral over the immediately preceding 16 slots.
    harmonic = Q(1+252*7//10+1)
    assert arb(1)+arb(RAW).log() < ball(harmonic)
    refined = 8*WINDOW**2*(Q(1, 8*(limit-16))+(2*harmonic+1)/RAW)+huge
    print("Cutoff, all integers, refined, above period", limit.bit_length()-1,
          float(all_integers), float(refined), float(huge))
    return refined


def forecast():
    low, high, tight = density()
    mass_low, mass_high, best, bt = prime_mass()
    large_tail(2**58)
    tail = large_tail(2**64)
    alpha = low*(1-Q(2**58, RAW))
    beta = high*(1+Q(2**64, RAW))
    floor = ball(8*WINDOW**2*alpha*(alpha-Q(1, WINDOW)-Q(2**58, RAW)))*mass_low
    main = ball(8*WINDOW**2*beta**2)*mass_high
    refined = 8*WINDOW**2*(ball(tight*(1+Q(2**45, RAW)))**2*best+ball(beta)**2*bt)
    cap = refined+ball(tail)
    assert 0 < floor < cap < main+ball(tail)
    print("Expected pair incidences, dyadic cap, rational bounds, same root bounds",
          *map(float, (main+ball(tail), floor, cap, floor/4, refined/4+ball(tail))))
    composite_gcd(best+bt)
    minimum = WINDOW*Q(".09034256")
    variance = WINDOW*Q(".092728")*(1-Q(".092728"))
    threshold = 6_000_000
    risk = variance/(variance+(minimum-threshold)**2)
    strike = strike_loss(WINDOW, 165_000_000)
    assert minimum > threshold
    affected = 2*cap
    print("Mean survivors at least, affected at most, isolated at least, ratio of means",
          float(minimum), float(affected), float(ball(minimum)-affected),
          float(1/(1-affected/ball(minimum))))
    print("Low supply risk, strike risk, 1 percent affected or low supply or strike overrun",
          float(risk), float(strike), float(ball(risk+strike)+affected/(threshold//100)))
    print("Days remaining with screen", float(budget(WINDOW)-10))


def pair_count(groups, length):
    total = sum(comb(len(labels), 2) for labels in groups.values())
    forbidden = sum(comb(count, 2) for labels in groups.values()
                    for count in Counter(i % length for i in labels).values())
    return total-forbidden


def miniature():
    counts = Counter()
    for _, rows in lines():
        n = len(rows)
        by_prime, by_root = defaultdict(list), defaultdict(list)
        kept = [i for i, (_, keep, _) in enumerate(rows) if keep]
        for i in kept:
            for p, _ in fmpz(rows[i][0]).factor():
                p = int(p)
                assert p > 63 and p % 16 in (1, 15)
                by_prime[p].append(i)
                by_root[p, i % p].append(i)
        pairs = []
        for i, j in combinations(kept, 2):
            counts["pairs"] += 1
            common = gcd(rows[i][0], rows[j][0])
            if common > 1:
                counts["composite gcds"] += not fmpz(common).is_prime()
                for p, _ in fmpz(common).factor():
                    pairs.append((i, j, (i-j) % int(p) == 0))
        counts["common primes"] += len(pairs)
        counts["same root"] += sum(same for _, _, same in pairs)
        for bits in range(1, min(5, n.bit_length()-1)+1):
            length = 1 << bits
            possible = [same for i, j, same in pairs if (i-j) % length]
            assert len(possible) == pair_count(by_prime, length)
            assert sum(possible) == pair_count(by_root, length)
            counts["widths"] += 1
            if n <= 64:
                common = repeated = 0
                for start, stride in product(range(n), range(1, n, 2)):
                    selected = set(sample(n, start, stride, length))
                    shared = [same for i, j, same in pairs if i in selected and j in selected]
                    common += len(shared)
                    repeated += sum(shared)
                    counts["scans"] += 1
                assert 2*common == length**2*len(possible)
                assert 2*repeated == length**2*sum(possible)
                counts["sampled pair incidences"] += common
    fixed = sum({0, 1} <= set(sample(8, start, 1, 2)) for start in range(8))
    assert Q(fixed, 8) > Q(2, 8)**2
    # A split quartic with four simple roots at each prime, using the small line at k=12.
    def value(i):
        k = 1 << 12
        c = -1-k-16*(33+2*i)
        return (2*k*k-1)**2-2*(k*k+(k+1)**2-c*c)**2

    roots = {}
    for p in (17, 31, 47):
        roots[p] = [i for i in range(p) if value(i) % p == 0]
        if len(roots[p]) == 4:
            assert sum(value(i) % (p*p) == 0 for i in range(p*p)) == 4
            counts["simple squares"] += 1
    for p, q in combinations(roots, 2):
        assert sum(value(i) % (p*q) == 0 for i in range(p*q)) == len(roots[p])*len(roots[q])
        counts["mixed products"] += 1
    assert counts["simple squares"] >= 2
    print("Miniature", dict(counts))


if __name__ == "__main__":
    ctx.prec = 144
    ctx.threads = 1
    start = process_time()
    forecast()
    miniature()
    print("CPU excluding imports", process_time()-start)
